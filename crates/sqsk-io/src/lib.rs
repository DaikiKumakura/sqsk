//! Input opening with content-based compression detection and source
//! integrity hashing (SHA-256 and byte count of the raw, compressed bytes).

#![forbid(unsafe_code)]

use sqsk_hash::Sha256Stream;
use std::cell::RefCell;
use std::fmt;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;
use std::rc::Rc;

/// Detected compression.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Compression {
    /// Plain bytes.
    None,
    /// gzip, including concatenated members and BGZF.
    Gzip,
    /// Zstandard.
    Zstd,
    /// bzip2 (detected; not decodable in this version).
    Bzip2,
    /// xz (detected; not decodable in this version).
    Xz,
}

impl Compression {
    /// Name used in metadata.
    pub fn name(self) -> &'static str {
        match self {
            Self::None => "none",
            Self::Gzip => "gzip",
            Self::Zstd => "zstd",
            Self::Bzip2 => "bzip2",
            Self::Xz => "xz",
        }
    }

    /// Detect from leading magic bytes. Extensions are never consulted.
    pub fn detect(head: &[u8]) -> Self {
        if head.starts_with(&[0x1f, 0x8b]) {
            Self::Gzip
        } else if head.starts_with(&[0x28, 0xb5, 0x2f, 0xfd]) {
            Self::Zstd
        } else if head.starts_with(b"BZh") {
            Self::Bzip2
        } else if head.starts_with(&[0xfd, b'7', b'z', b'X', b'Z', 0]) {
            Self::Xz
        } else {
            Self::None
        }
    }
}

/// Input error.
#[derive(Debug)]
pub enum InputError {
    /// Underlying I/O error.
    Io(io::Error),
    /// Compression recognised but not supported by this version.
    UnsupportedCompression(Compression),
}

impl fmt::Display for InputError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(e) => write!(f, "{e}"),
            Self::UnsupportedCompression(c) => {
                write!(
                    f,
                    "{} compression is detected but not supported in this version of sqsk",
                    c.name()
                )
            }
        }
    }
}

impl std::error::Error for InputError {}

impl From<io::Error> for InputError {
    fn from(e: io::Error) -> Self {
        Self::Io(e)
    }
}

/// Integrity record of the raw source bytes.
#[derive(Clone, Default)]
pub struct SourceDigest {
    state: Rc<RefCell<(Sha256Stream, u64)>>,
}

impl SourceDigest {
    /// Bytes read so far.
    pub fn byte_length(&self) -> u64 {
        self.state.borrow().1
    }

    /// SHA-256 of all bytes read so far (lowercase hex).
    pub fn sha256_hex(&self) -> String {
        let digest = self.state.borrow().0.clone().finalize();
        digest.iter().map(|b| format!("{b:02x}")).collect()
    }
}

struct Tee<R> {
    inner: R,
    digest: SourceDigest,
}

impl<R: Read> Read for Tee<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        let mut s = self.digest.state.borrow_mut();
        s.0.update(&buf[..n]);
        s.1 += n as u64;
        Ok(n)
    }
}

type RawReader = BufReader<Tee<Box<dyn Read>>>;

/// Decodes every concatenated zstd frame until the raw input is exhausted, so
/// multi-frame files are read completely and the source digest covers all bytes.
struct MultiZstd {
    dec: Option<ruzstd::decoding::StreamingDecoder<RawReader, ruzstd::decoding::FrameDecoder>>,
}

fn zstd_err(e: impl std::fmt::Display) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, e.to_string())
}

impl MultiZstd {
    fn new(raw: RawReader) -> io::Result<Self> {
        let dec = ruzstd::decoding::StreamingDecoder::new(raw).map_err(zstd_err)?;
        Ok(Self { dec: Some(dec) })
    }
}

impl Read for MultiZstd {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        loop {
            let Some(dec) = self.dec.as_mut() else {
                return Ok(0);
            };
            let n = dec.read(buf)?;
            if n > 0 || buf.is_empty() {
                return Ok(n);
            }
            let mut raw = self.dec.take().expect("decoder present").into_inner();
            if raw.fill_buf()?.is_empty() {
                return Ok(0);
            }
            self.dec = Some(ruzstd::decoding::StreamingDecoder::new(raw).map_err(zstd_err)?);
        }
    }
}

/// An opened input.
pub struct Input {
    /// Decompressed byte stream.
    pub reader: Box<dyn BufRead>,
    /// Detected compression.
    pub compression: Compression,
    /// Digest over the raw bytes (complete once the reader is exhausted).
    pub digest: SourceDigest,
}

/// Open a path, or standard input for `-`.
pub fn open(path: &str) -> Result<Input, InputError> {
    let raw: Box<dyn Read> = if path == "-" {
        Box::new(io::stdin().lock())
    } else {
        Box::new(File::open(Path::new(path))?)
    };
    from_reader(raw)
}

/// Wrap any reader: detect compression, hash raw bytes, decompress.
pub fn from_reader(raw: Box<dyn Read>) -> Result<Input, InputError> {
    let digest = SourceDigest::default();
    let mut buffered = BufReader::with_capacity(
        1 << 16,
        Tee {
            inner: raw,
            digest: digest.clone(),
        },
    );
    let head = buffered.fill_buf()?.to_vec();
    let compression = Compression::detect(&head);
    let reader: Box<dyn BufRead> = match compression {
        Compression::None => Box::new(buffered),
        Compression::Gzip => Box::new(BufReader::with_capacity(
            1 << 16,
            flate2::bufread::MultiGzDecoder::new(buffered),
        )),
        Compression::Zstd => Box::new(BufReader::with_capacity(1 << 16, MultiZstd::new(buffered)?)),
        c => return Err(InputError::UnsupportedCompression(c)),
    };
    Ok(Input {
        reader,
        compression,
        digest,
    })
}
