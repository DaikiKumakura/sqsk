//! Block type and codec registries (specification section 19.5 / 19.6).
//! Numeric identifiers are part of the wire format and never reassigned.

/// Block types.
pub mod block_type {
    /// Exact statistics (canonical JSON payload).
    pub const EXACT_STATISTICS: u16 = 0x0001;
    /// Exact small set of 64-bit hashes.
    pub const EXACT_SMALL_SET: u16 = 0x0002;
    /// Provenance.
    pub const PROVENANCE: u16 = 0x0003;
    /// Reference metadata.
    pub const REFERENCE_METADATA: u16 = 0x0004;
    /// Exact interval union (sorted disjoint intervals per contig).
    pub const INTERVAL_UNION: u16 = 0x0005;
    /// ExaLogLog, densely packed registers or sparse tokens.
    pub const EXALOGLOG_PACKED: u16 = 0x0101;
    /// ExaLogLog, aligned registers.
    pub const EXALOGLOG_ALIGNED: u16 = 0x0102;
    /// HyperLogLog (6-bit packed registers).
    pub const HYPERLOGLOG: u16 = 0x0103;
    /// UltraLogLog.
    pub const ULTRALOGLOG: u16 = 0x0104;
    /// HyperLogLog++.
    pub const HYPERLOGLOG_PLUS_PLUS: u16 = 0x0105;
    /// Bottom-k.
    pub const BOTTOM_K: u16 = 0x0201;
    /// FracMinHash.
    pub const FRACMINHASH: u16 = 0x0202;
    /// SetSketch1.
    pub const SETSKETCH1: u16 = 0x0203;
    /// SetSketch2.
    pub const SETSKETCH2: u16 = 0x0204;
    /// Theta sketch.
    pub const THETA: u16 = 0x0205;
    /// MinHash.
    pub const MINHASH: u16 = 0x0206;
    /// ProbMinHash.
    pub const PROBMINHASH: u16 = 0x0207;
    /// Sampled frequency spectrum.
    pub const SAMPLED_FREQUENCY_SPECTRUM: u16 = 0x0301;
    /// Count-Min sketch.
    pub const COUNT_MIN: u16 = 0x0302;
    /// SpaceSaving.
    pub const SPACE_SAVING: u16 = 0x0303;
    /// Exact frequency histogram.
    pub const EXACT_FREQUENCY_HISTOGRAM: u16 = 0x0304;
    /// Embedded sourmash signature.
    pub const SOURMASH_SIGNATURE: u16 = 0x0401;
    /// External QC metadata.
    pub const EXTERNAL_QC: u16 = 0x0402;
    /// Apache DataSketches payload.
    pub const DATASKETCHES: u16 = 0x0403;
    /// Partition index.
    pub const PARTITION_INDEX: u16 = 0x0501;
    /// Hierarchical sketch cube.
    pub const SKETCH_CUBE: u16 = 0x0502;
    /// Catalog metadata.
    pub const CATALOG_METADATA: u16 = 0x0503;
    /// First identifier of the private/experimental extension range.
    pub const EXTENSION_FIRST: u16 = 0xF000;

    /// Whether this reader implementation knows the block type.
    pub fn is_known(t: u16) -> bool {
        matches!(t, 0x0001..=0x0005 | 0x0101..=0x0105 | 0x0201..=0x0207 | 0x0301..=0x0304 | 0x0401..=0x0403 | 0x0501..=0x0503)
    }
}

/// Codec identifiers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u16)]
pub enum Codec {
    /// Stored bytes are the payload.
    Uncompressed = 0,
    /// Zstandard frame (RFC 8878).
    Zstd = 1,
    /// gzip member (RFC 1952).
    Gzip = 2,
}

impl Codec {
    /// Parse a wire identifier.
    pub fn from_id(id: u16) -> Option<Self> {
        Some(match id {
            0 => Self::Uncompressed,
            1 => Self::Zstd,
            2 => Self::Gzip,
            _ => return None,
        })
    }
}

/// Block flag: a reader that does not understand the block must reject the file.
pub const BLOCK_FLAG_REQUIRED: u16 = 0x0001;
