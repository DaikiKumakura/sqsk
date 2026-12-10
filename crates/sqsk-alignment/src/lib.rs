//! SAM/BAM input: alignment records turned into reads in their original
//! orientation (SAM specification 1.4), as `samtools fastq` does by default:
//! - secondary (0x100) and supplementary (0x800) records are skipped, so a
//!   read is counted once (MEMO 8.4); unmapped, duplicate and QC-fail reads
//!   are kept;
//! - reverse-strand records (0x10) are reverse-complemented (IUPAC codes) and
//!   their qualities reversed;
//! - `/1` or `/2` is appended to the name when exactly one of READ1 (0x40)
//!   and READ2 (0x80) is set, so read-id identity matches FASTQ files with
//!   mate suffixes;
//! - a primary record without SEQ (`*`) is an error rather than an empty
//!   biological sequence.
//!
//! BAM cannot store lower-case bases, so BAM input is upper case; SAM input
//! keeps the case it has (profiles normalise case).

#![forbid(unsafe_code)]

use noodles_bam as bam;
use noodles_sam as sam;
use sam::alignment::RecordBuf;
use sqsk_fastx::Record;
use std::fmt;
use std::io::{self, BufRead};

/// Alignment container kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    /// Text SAM with a header.
    Sam,
    /// BAM (after BGZF decompression).
    Bam,
}

impl Kind {
    /// Media type used in metadata.
    pub fn media_type(self) -> &'static str {
        match self {
            Self::Sam => "text/x-sam",
            Self::Bam => "application/x-bam",
        }
    }
}

/// Recognise decompressed SAM (header line first) or BAM (magic) content.
pub fn sniff(head: &[u8]) -> Option<Kind> {
    if head.starts_with(b"BAM\x01") {
        return Some(Kind::Bam);
    }
    let sam_header = [b"@HD\t", b"@SQ\t", b"@RG\t", b"@PG\t", b"@CO\t"];
    sam_header
        .iter()
        .any(|h| head.starts_with(*h))
        .then_some(Kind::Sam)
}

/// Error reading alignment input.
#[derive(Debug)]
pub struct AlignmentError(pub String);

impl fmt::Display for AlignmentError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for AlignmentError {}

impl From<io::Error> for AlignmentError {
    fn from(e: io::Error) -> Self {
        Self(e.to_string())
    }
}

/// Counts of records seen and skipped.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct AlignmentStats {
    /// Alignment records read.
    pub records: u64,
    /// Secondary records skipped.
    pub secondary: u64,
    /// Supplementary records skipped.
    pub supplementary: u64,
}

enum Inner {
    Sam(sam::io::Reader<Box<dyn BufRead>>),
    Bam(bam::io::Reader<Box<dyn BufRead>>),
}

/// Streaming reader of reads from SAM or BAM.
pub struct AlignmentReader {
    kind: Kind,
    inner: Inner,
    header: sam::Header,
    buf: RecordBuf,
    stats: AlignmentStats,
}

/// IUPAC complement (as samtools), preserving case.
fn complement(b: u8) -> u8 {
    let c = match b.to_ascii_uppercase() {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'M' => b'K',
        b'K' => b'M',
        b'R' => b'Y',
        b'Y' => b'R',
        b'V' => b'B',
        b'B' => b'V',
        b'H' => b'D',
        b'D' => b'H',
        other => other, // W, S, N, '=' are self-complementary
    };
    if b.is_ascii_lowercase() {
        c.to_ascii_lowercase()
    } else {
        c
    }
}

impl AlignmentReader {
    /// Open decompressed SAM or BAM content and read its header.
    pub fn new(kind: Kind, reader: Box<dyn BufRead>) -> Result<Self, AlignmentError> {
        let (inner, header) = match kind {
            Kind::Sam => {
                let mut r = sam::io::Reader::new(reader);
                let h = r.read_header()?;
                (Inner::Sam(r), h)
            }
            Kind::Bam => {
                let mut r = bam::io::Reader::from(reader);
                let h = r.read_header()?;
                (Inner::Bam(r), h)
            }
        };
        Ok(Self {
            kind,
            inner,
            header,
            buf: RecordBuf::default(),
            stats: AlignmentStats::default(),
        })
    }

    /// Container kind.
    pub fn kind(&self) -> Kind {
        self.kind
    }

    /// Record counts so far.
    pub fn stats(&self) -> AlignmentStats {
        self.stats
    }

    /// Next read (skipping secondary and supplementary records); `false` at
    /// the end.
    pub fn next_record(&mut self, rec: &mut Record) -> Result<bool, AlignmentError> {
        loop {
            let n = match &mut self.inner {
                Inner::Sam(r) => r.read_record_buf(&self.header, &mut self.buf)?,
                Inner::Bam(r) => r.read_record_buf(&self.header, &mut self.buf)?,
            };
            if n == 0 {
                return Ok(false);
            }
            self.stats.records += 1;
            let flags = self.buf.flags();
            if flags.is_secondary() {
                self.stats.secondary += 1;
                continue;
            }
            if flags.is_supplementary() {
                self.stats.supplementary += 1;
                continue;
            }
            let name = self.buf.name().map(|n| n.to_vec()).unwrap_or_default();
            if name.is_empty() {
                return Err(AlignmentError(format!(
                    "record {}: no read name",
                    self.stats.records
                )));
            }
            let seq: &[u8] = self.buf.sequence().as_ref();
            if seq.is_empty() {
                return Err(AlignmentError(format!(
                    "record {} ({}): primary alignment without SEQ; refusing to treat it as an empty sequence",
                    self.stats.records,
                    String::from_utf8_lossy(&name)
                )));
            }
            let qual: &[u8] = self.buf.quality_scores().as_ref();
            rec.header.clear();
            rec.header.extend_from_slice(&name);
            match (flags.is_first_segment(), flags.is_last_segment()) {
                (true, false) => rec.header.extend_from_slice(b"/1"),
                (false, true) => rec.header.extend_from_slice(b"/2"),
                _ => {}
            }
            rec.seq.clear();
            if let Some(&bad) = qual.iter().find(|&&s| s > 93) {
                return Err(AlignmentError(format!(
                    "record {}: quality score {bad} outside the SAM range 0..=93",
                    self.stats.records
                )));
            }
            let mut q: Option<Vec<u8>> =
                (!qual.is_empty()).then(|| qual.iter().map(|&s| s + 33).collect());
            if flags.is_reverse_complemented() {
                rec.seq.extend(seq.iter().rev().map(|&b| complement(b)));
                if let Some(q) = q.as_mut() {
                    q.reverse();
                }
            } else {
                rec.seq.extend_from_slice(seq);
            }
            rec.qual = q;
            return Ok(true);
        }
    }
}
