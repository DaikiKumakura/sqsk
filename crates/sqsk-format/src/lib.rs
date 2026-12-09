//! The SQSK binary container, format version 0.1 (unstable until 0.9).
//!
//! Layout (all integers little-endian, all offsets absolute):
//!
//! ```text
//! 0        FixedHeader (32 bytes)
//! 32       Metadata: canonical JSON (RFC 8785), `metadata_len` bytes
//! 32+L     CRC32C of the metadata bytes (u32)
//! D        BlockDirectory: block_count x 40-byte entries (D = directory offset)
//! D+40n    CRC32C of the directory bytes (u32)
//! ...      Payload blocks
//! end-32   Footer: SHA-256 of all preceding bytes
//! ```
//!
//! The metadata and directory checksums extend the specification so that a
//! reader using HTTP range requests can verify every structure it reads
//! without downloading the whole file (see `spec/format-v0.md`).

#![forbid(unsafe_code)]

pub mod canonical_json;
pub mod codec;
pub mod registry;

use registry::{BLOCK_FLAG_REQUIRED, Codec};
use serde_json::Value;
use sha2::{Digest, Sha256};
use std::fmt;
use std::io::{Read, Seek, SeekFrom};

/// File magic.
pub const MAGIC: &[u8; 4] = b"SQSK";
/// Major format version written by this implementation.
pub const MAJOR_VERSION: u16 = 0;
/// Minor format version written by this implementation.
pub const MINOR_VERSION: u16 = 1;
/// Metadata `format_version` string.
pub const FORMAT_VERSION: &str = "0.1";
/// Header size.
pub const HEADER_LEN: usize = 32;
/// Directory entry size.
pub const ENTRY_LEN: usize = 40;
/// Footer size.
pub const FOOTER_LEN: usize = 32;
/// Required features understood by this reader.
pub const KNOWN_FEATURES: &[&str] = &[];

/// Format error.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FormatError {
    /// Not an SQSK file or unsupported version.
    Unsupported(String),
    /// Structural or checksum failure.
    Corrupt(String),
    /// A configured safety limit was exceeded.
    LimitExceeded(String),
    /// Metadata violates the schema.
    Metadata(String),
    /// I/O failure.
    Io(String),
}

impl fmt::Display for FormatError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unsupported(m) => write!(f, "unsupported: {m}"),
            Self::Corrupt(m) => write!(f, "corrupt: {m}"),
            Self::LimitExceeded(m) => write!(f, "limit exceeded: {m}"),
            Self::Metadata(m) => write!(f, "metadata: {m}"),
            Self::Io(m) => write!(f, "I/O: {m}"),
        }
    }
}

impl std::error::Error for FormatError {}

impl From<std::io::Error> for FormatError {
    fn from(e: std::io::Error) -> Self {
        Self::Io(e.to_string())
    }
}

/// Reader safety limits.
#[derive(Debug, Clone, Copy)]
pub struct Limits {
    /// Maximum metadata length in bytes.
    pub max_metadata_len: u32,
    /// Maximum number of blocks.
    pub max_blocks: u32,
    /// Maximum uncompressed length of one block.
    pub max_block_len: u64,
}

impl Default for Limits {
    fn default() -> Self {
        Self {
            max_metadata_len: 64 << 20,
            max_blocks: 1 << 20,
            max_block_len: 4 << 30,
        }
    }
}

/// One payload block (uncompressed bytes in memory).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Block {
    /// Block type (see [`registry::block_type`]).
    pub block_type: u16,
    /// Profile identifier (index into metadata `profiles`).
    pub profile_id: u16,
    /// Codec used when stored.
    pub codec: Codec,
    /// Flags ([`BLOCK_FLAG_REQUIRED`]).
    pub flags: u16,
    /// Uncompressed payload.
    pub payload: Vec<u8>,
}

/// Decoded directory entry.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DirectoryEntry {
    /// Block type.
    pub block_type: u16,
    /// Profile id.
    pub profile_id: u16,
    /// Codec id (may be unknown for optional blocks).
    pub codec_id: u16,
    /// Flags.
    pub flags: u16,
    /// Absolute offset of stored bytes.
    pub offset: u64,
    /// Stored length.
    pub length: u64,
    /// Uncompressed length.
    pub uncompressed_length: u64,
    /// CRC32C of stored bytes.
    pub crc32c: u32,
}

impl DirectoryEntry {
    /// Whether the block is required.
    pub fn is_required(&self) -> bool {
        self.flags & BLOCK_FLAG_REQUIRED != 0
    }

    fn encode(&self, out: &mut Vec<u8>) {
        out.extend_from_slice(&self.block_type.to_le_bytes());
        out.extend_from_slice(&self.profile_id.to_le_bytes());
        out.extend_from_slice(&self.codec_id.to_le_bytes());
        out.extend_from_slice(&self.flags.to_le_bytes());
        out.extend_from_slice(&self.offset.to_le_bytes());
        out.extend_from_slice(&self.length.to_le_bytes());
        out.extend_from_slice(&self.uncompressed_length.to_le_bytes());
        out.extend_from_slice(&self.crc32c.to_le_bytes());
        out.extend_from_slice(&0u32.to_le_bytes());
    }

    fn decode(b: &[u8]) -> Result<Self, FormatError> {
        let u16at = |i: usize| u16::from_le_bytes([b[i], b[i + 1]]);
        let u64at = |i: usize| u64::from_le_bytes(b[i..i + 8].try_into().expect("8 bytes"));
        let reserved = u32::from_le_bytes(b[36..40].try_into().expect("4 bytes"));
        if reserved != 0 {
            return Err(FormatError::Corrupt(
                "nonzero reserved field in directory entry".into(),
            ));
        }
        Ok(Self {
            block_type: u16at(0),
            profile_id: u16at(2),
            codec_id: u16at(4),
            flags: u16at(6),
            offset: u64at(8),
            length: u64at(16),
            uncompressed_length: u64at(24),
            crc32c: u32::from_le_bytes(b[32..36].try_into().expect("4 bytes")),
        })
    }
}

/// A complete container held in memory.
#[derive(Debug, Clone, PartialEq)]
pub struct Container {
    /// Metadata object.
    pub metadata: Value,
    /// Blocks in directory order.
    pub blocks: Vec<Block>,
}

impl Container {
    /// Serialize deterministically: identical input yields identical bytes.
    pub fn encode(&self) -> Result<Vec<u8>, FormatError> {
        validate_metadata(&self.metadata)?;
        let meta = canonical_json::to_canonical(&self.metadata)
            .map_err(|e| FormatError::Metadata(e.to_string()))?;
        let meta_len = u32::try_from(meta.len())
            .map_err(|_| FormatError::LimitExceeded("metadata > 4 GiB".into()))?;
        let n = u32::try_from(self.blocks.len())
            .map_err(|_| FormatError::LimitExceeded("too many blocks".into()))?;
        let dir_offset = (HEADER_LEN + meta.len() + 4) as u64;
        let mut offset = dir_offset + (ENTRY_LEN as u64) * u64::from(n) + 4;
        let mut stored = Vec::with_capacity(self.blocks.len());
        let mut dir = Vec::with_capacity(self.blocks.len() * ENTRY_LEN);
        for b in &self.blocks {
            let data = codec::compress(b.codec, &b.payload);
            let e = DirectoryEntry {
                block_type: b.block_type,
                profile_id: b.profile_id,
                codec_id: b.codec as u16,
                flags: b.flags,
                offset,
                length: data.len() as u64,
                uncompressed_length: b.payload.len() as u64,
                crc32c: crc32c::crc32c(&data),
            };
            e.encode(&mut dir);
            offset += data.len() as u64;
            stored.push(data);
        }
        let mut out = Vec::with_capacity(offset as usize + FOOTER_LEN);
        out.extend_from_slice(MAGIC);
        out.extend_from_slice(&MAJOR_VERSION.to_le_bytes());
        out.extend_from_slice(&MINOR_VERSION.to_le_bytes());
        out.extend_from_slice(&0u32.to_le_bytes()); // flags
        out.extend_from_slice(&meta_len.to_le_bytes());
        out.extend_from_slice(&n.to_le_bytes());
        out.extend_from_slice(&dir_offset.to_le_bytes());
        let hcrc = crc32c::crc32c(&out[..28]);
        out.extend_from_slice(&hcrc.to_le_bytes());
        out.extend_from_slice(&meta);
        out.extend_from_slice(&crc32c::crc32c(&meta).to_le_bytes());
        out.extend_from_slice(&dir);
        out.extend_from_slice(&crc32c::crc32c(&dir).to_le_bytes());
        for s in stored {
            out.extend_from_slice(&s);
        }
        let digest: [u8; 32] = Sha256::digest(&out).into();
        out.extend_from_slice(&digest);
        Ok(out)
    }

    /// Decode and fully verify a complete file held in memory. Unknown
    /// optional blocks are preserved with their stored bytes when the codec is
    /// known, so compatible copies keep them.
    pub fn decode(bytes: &[u8], limits: Limits) -> Result<Self, FormatError> {
        let mut r = Reader::open(std::io::Cursor::new(bytes), limits)?;
        r.verify_footer()?;
        let mut blocks = Vec::new();
        for i in 0..r.entries().len() {
            let e = r.entries()[i];
            match Codec::from_id(e.codec_id) {
                Some(codec) => {
                    let payload = r.read_block(i)?;
                    blocks.push(Block {
                        block_type: e.block_type,
                        profile_id: e.profile_id,
                        codec,
                        flags: e.flags,
                        payload,
                    });
                }
                None if e.is_required() => {
                    return Err(FormatError::Unsupported(format!(
                        "required block {i} uses unknown codec {}",
                        e.codec_id
                    )));
                }
                None => {}
            }
        }
        Ok(Self {
            metadata: r.metadata().clone(),
            blocks,
        })
    }
}

/// Validate the minimal metadata schema.
pub fn validate_metadata(m: &Value) -> Result<(), FormatError> {
    let obj = m
        .as_object()
        .ok_or_else(|| FormatError::Metadata("metadata must be a JSON object".into()))?;
    for (key, kind) in [
        ("format_version", "string"),
        ("producer", "object"),
        ("source", "object"),
        ("profiles", "array"),
        ("sketch_descriptors", "array"),
        ("reference_identifiers", "array"),
        ("provenance", "object"),
        ("statistics", "object"),
        ("required_features", "array"),
        ("extensions", "object"),
    ] {
        let v = obj
            .get(key)
            .ok_or_else(|| FormatError::Metadata(format!("missing field {key}")))?;
        let ok = match kind {
            "string" => v.is_string(),
            "object" => v.is_object(),
            _ => v.is_array(),
        };
        if !ok {
            return Err(FormatError::Metadata(format!(
                "field {key} must be a {kind}"
            )));
        }
    }
    for f in obj["required_features"].as_array().expect("checked") {
        let name = f
            .as_str()
            .ok_or_else(|| FormatError::Metadata("required_features must hold strings".into()))?;
        if !KNOWN_FEATURES.contains(&name) {
            return Err(FormatError::Unsupported(format!(
                "required feature {name:?}"
            )));
        }
    }
    Ok(())
}

/// Random-access reader over any `Read + Seek` source. Reads and verifies
/// the header, metadata and directory on open; blocks are read on demand.
pub struct Reader<R> {
    inner: R,
    file_len: u64,
    metadata: Value,
    entries: Vec<DirectoryEntry>,
    limits: Limits,
}

impl<R: Read + Seek> Reader<R> {
    /// Open and verify structure (header, metadata, directory checksums and ranges).
    pub fn open(mut inner: R, limits: Limits) -> Result<Self, FormatError> {
        let file_len = inner.seek(SeekFrom::End(0))?;
        if file_len < (HEADER_LEN + 4 + 4 + FOOTER_LEN) as u64 {
            return Err(FormatError::Corrupt("file too short".into()));
        }
        inner.seek(SeekFrom::Start(0))?;
        let mut h = [0u8; HEADER_LEN];
        inner.read_exact(&mut h)?;
        if &h[..4] != MAGIC {
            return Err(FormatError::Unsupported("bad magic".into()));
        }
        let hcrc = u32::from_le_bytes(h[28..32].try_into().expect("4 bytes"));
        if crc32c::crc32c(&h[..28]) != hcrc {
            return Err(FormatError::Corrupt("header CRC mismatch".into()));
        }
        let major = u16::from_le_bytes([h[4], h[5]]);
        if major != MAJOR_VERSION {
            return Err(FormatError::Unsupported(format!("major version {major}")));
        }
        let flags = u32::from_le_bytes(h[8..12].try_into().expect("4 bytes"));
        if flags != 0 {
            return Err(FormatError::Unsupported(format!("header flags {flags:#x}")));
        }
        let meta_len = u32::from_le_bytes(h[12..16].try_into().expect("4 bytes"));
        let n = u32::from_le_bytes(h[16..20].try_into().expect("4 bytes"));
        let dir_offset = u64::from_le_bytes(h[20..28].try_into().expect("8 bytes"));
        if meta_len > limits.max_metadata_len {
            return Err(FormatError::LimitExceeded(format!(
                "metadata length {meta_len}"
            )));
        }
        if n > limits.max_blocks {
            return Err(FormatError::LimitExceeded(format!("block count {n}")));
        }
        let body_end = file_len - FOOTER_LEN as u64;
        let meta_end = HEADER_LEN as u64 + u64::from(meta_len) + 4;
        let dir_len = u64::from(n) * ENTRY_LEN as u64;
        let dir_end = dir_offset
            .checked_add(dir_len + 4)
            .ok_or_else(|| FormatError::Corrupt("directory overflow".into()))?;
        if meta_end > body_end || dir_offset < meta_end || dir_end > body_end {
            return Err(FormatError::Corrupt(
                "metadata or directory out of range".into(),
            ));
        }
        let mut meta = vec![0u8; meta_len as usize];
        inner.read_exact(&mut meta)?;
        let mut crc = [0u8; 4];
        inner.read_exact(&mut crc)?;
        if crc32c::crc32c(&meta) != u32::from_le_bytes(crc) {
            return Err(FormatError::Corrupt("metadata CRC mismatch".into()));
        }
        let metadata = canonical_json::parse_strict(&meta)
            .map_err(|e| FormatError::Metadata(e.to_string()))?;
        // Metadata must be stored in canonical form, so decode/encode is the identity.
        if canonical_json::to_canonical(&metadata).ok().as_deref() != Some(meta.as_slice()) {
            return Err(FormatError::Metadata(
                "metadata is not canonical JSON (RFC 8785 + SQSK rules)".into(),
            ));
        }
        validate_metadata(&metadata)?;
        inner.seek(SeekFrom::Start(dir_offset))?;
        let mut dir = vec![0u8; dir_len as usize];
        inner.read_exact(&mut dir)?;
        inner.read_exact(&mut crc)?;
        if crc32c::crc32c(&dir) != u32::from_le_bytes(crc) {
            return Err(FormatError::Corrupt("directory CRC mismatch".into()));
        }
        let entries = dir
            .as_chunks::<ENTRY_LEN>()
            .0
            .iter()
            .map(|b| DirectoryEntry::decode(b))
            .collect::<Result<Vec<_>, _>>()?;
        // Range checks: payloads inside [dir_end, body_end) and non-overlapping.
        let mut ranges: Vec<(u64, u64)> = Vec::with_capacity(entries.len());
        for (i, e) in entries.iter().enumerate() {
            let end = e
                .offset
                .checked_add(e.length)
                .ok_or_else(|| FormatError::Corrupt(format!("block {i} overflow")))?;
            if e.offset < dir_end || end > body_end {
                return Err(FormatError::Corrupt(format!("block {i} out of range")));
            }
            if e.is_required() && !registry::block_type::is_known(e.block_type) {
                return Err(FormatError::Unsupported(format!(
                    "required block {i} has unknown type {:#06x}",
                    e.block_type
                )));
            }
            ranges.push((e.offset, end));
        }
        ranges.sort_unstable();
        if ranges.windows(2).any(|w| w[0].1 > w[1].0) {
            return Err(FormatError::Corrupt("overlapping payloads".into()));
        }
        Ok(Self {
            inner,
            file_len,
            metadata,
            entries,
            limits,
        })
    }

    /// Metadata.
    pub fn metadata(&self) -> &Value {
        &self.metadata
    }

    /// Directory entries.
    pub fn entries(&self) -> &[DirectoryEntry] {
        &self.entries
    }

    /// Read, CRC-check and decompress block `i`.
    pub fn read_block(&mut self, i: usize) -> Result<Vec<u8>, FormatError> {
        let e = *self
            .entries
            .get(i)
            .ok_or_else(|| FormatError::Corrupt(format!("no block {i}")))?;
        let codec = Codec::from_id(e.codec_id)
            .ok_or_else(|| FormatError::Unsupported(format!("codec {}", e.codec_id)))?;
        if e.length > self.limits.max_block_len {
            return Err(FormatError::LimitExceeded(format!(
                "block {i} stored length {}",
                e.length
            )));
        }
        self.inner.seek(SeekFrom::Start(e.offset))?;
        let mut data = vec![0u8; e.length as usize];
        self.inner.read_exact(&mut data)?;
        if crc32c::crc32c(&data) != e.crc32c {
            return Err(FormatError::Corrupt(format!("block {i} CRC mismatch")));
        }
        codec::decompress(
            codec,
            &data,
            e.uncompressed_length,
            self.limits.max_block_len,
        )
    }

    /// Verify the footer SHA-256 over all preceding bytes (reads the whole file).
    pub fn verify_footer(&mut self) -> Result<[u8; 32], FormatError> {
        self.inner.seek(SeekFrom::Start(0))?;
        let body = self.file_len - FOOTER_LEN as u64;
        let mut hasher = Sha256::new();
        let mut take = (&mut self.inner).take(body);
        let mut buf = vec![0u8; 1 << 16];
        loop {
            let k = take.read(&mut buf)?;
            if k == 0 {
                break;
            }
            hasher.update(&buf[..k]);
        }
        let mut footer = [0u8; 32];
        self.inner.read_exact(&mut footer)?;
        let digest: [u8; 32] = hasher.finalize().into();
        if digest != footer {
            return Err(FormatError::Corrupt("footer SHA-256 mismatch".into()));
        }
        Ok(digest)
    }
}

/// Minimal metadata skeleton with every required field.
pub fn empty_metadata(producer_version: &str) -> Value {
    serde_json::json!({
        "format_version": FORMAT_VERSION,
        "producer": {"name": "sqsk", "version": producer_version},
        "source": {},
        "profiles": [],
        "sketch_descriptors": [],
        "reference_identifiers": [],
        "provenance": {},
        "statistics": {},
        "required_features": [],
        "extensions": {}
    })
}
