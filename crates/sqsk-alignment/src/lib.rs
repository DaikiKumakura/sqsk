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
//! CRAM is decoded against a reference FASTA ([`load_reference`]) unless its
//! slices embed their reference or need none; the reference MD5 recorded in
//! each slice is checked, so a wrong reference is an error, not wrong reads.
//!
//! BAM cannot store lower-case bases, so BAM input is upper case; SAM input
//! keeps the case it has (profiles normalise case).

#![forbid(unsafe_code)]

use noodles_bam as bam;
use noodles_cram as cram;
use noodles_fasta as fasta;
use noodles_sam as sam;
use sam::alignment::RecordBuf;
use sam::alignment::record::cigar::op::Kind as OpKind;
use sqsk_fastx::Record;
use sqsk_profile::Anchor;
use std::collections::VecDeque;
use std::fmt;
use std::io::{self, BufRead};

/// Alignment container kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    /// Text SAM with a header.
    Sam,
    /// BAM (after BGZF decompression).
    Bam,
    /// CRAM 3.x.
    Cram,
}

impl Kind {
    /// Media type used in metadata.
    pub fn media_type(self) -> &'static str {
        match self {
            Self::Sam => "text/x-sam",
            Self::Bam => "application/x-bam",
            Self::Cram => "application/x-cram",
        }
    }
}

/// Recognise decompressed SAM (header line first) or BAM (magic) content.
pub fn sniff(head: &[u8]) -> Option<Kind> {
    if head.starts_with(b"BAM\x01") {
        return Some(Kind::Bam);
    }
    if head.starts_with(b"CRAM") {
        return Some(Kind::Cram);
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
    /// Primary records removed by the [`Filter`].
    pub excluded: u64,
}

/// Record filter applied after secondary and supplementary records are
/// skipped, with the semantics of `samtools view -F 0x400/0x200 -q N -r ID`.
/// The default keeps every primary record.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Filter {
    /// Drop records flagged as PCR/optical duplicates (0x400).
    pub exclude_duplicates: bool,
    /// Drop records failing quality checks (0x200).
    pub exclude_qcfail: bool,
    /// Drop records with MAPQ below this (unmapped records have MAPQ 0;
    /// 255, unavailable, passes as 255).
    pub min_mapq: u8,
    /// Keep only records whose RG tag equals this (records without RG are
    /// dropped).
    pub read_group: Option<String>,
}

impl Filter {
    /// Whether every record passes.
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }
}

enum Inner {
    Sam(sam::io::Reader<Box<dyn BufRead>>),
    Bam(bam::io::Reader<Box<dyn BufRead>>),
    Cram {
        reader: Box<cram::io::Reader<Box<dyn BufRead>>>,
        reference: fasta::Repository,
        container: Box<cram::io::reader::Container>,
        queue: VecDeque<RecordBuf>,
    },
}

/// Unclipped 5' position (1-based) of an alignment starting at `start`
/// with CIGAR `ops`: forward, start minus leading S/H clips; reverse, the
/// aligned end plus trailing S/H clips (Picard / samtools markdup).
fn five_prime(
    start: i64,
    ops: impl DoubleEndedIterator<Item = (OpKind, i64)> + Clone,
    reverse: bool,
) -> i64 {
    let clip = |o: &(OpKind, i64)| matches!(o.0, OpKind::SoftClip | OpKind::HardClip);
    if !reverse {
        return start - ops.take_while(clip).map(|o| o.1).sum::<i64>();
    }
    let span: i64 = ops
        .clone()
        .filter(|o| {
            matches!(
                o.0,
                OpKind::Match
                    | OpKind::Deletion
                    | OpKind::Skip
                    | OpKind::SequenceMatch
                    | OpKind::SequenceMismatch
            )
        })
        .map(|o| o.1)
        .sum();
    start + span - 1 + ops.rev().take_while(clip).map(|o| o.1).sum::<i64>()
}

/// Parse a CIGAR string (as in the MC tag).
fn parse_cigar(s: &[u8]) -> Option<Vec<(OpKind, i64)>> {
    let mut v = Vec::new();
    let mut n: i64 = 0;
    let mut digits = false;
    for &c in s {
        if c.is_ascii_digit() {
            n = n.checked_mul(10)?.checked_add(i64::from(c - b'0'))?;
            digits = true;
            continue;
        }
        let k = match c {
            b'M' => OpKind::Match,
            b'I' => OpKind::Insertion,
            b'D' => OpKind::Deletion,
            b'N' => OpKind::Skip,
            b'S' => OpKind::SoftClip,
            b'H' => OpKind::HardClip,
            b'P' => OpKind::Pad,
            b'=' => OpKind::SequenceMatch,
            b'X' => OpKind::SequenceMismatch,
            _ => return None,
        };
        if !digits {
            return None;
        }
        v.push((k, n));
        n = 0;
        digits = false;
    }
    (!digits && !v.is_empty()).then_some(v)
}

/// Reference sequences for CRAM decoding, read from FASTA content.
pub fn load_reference(reader: impl BufRead) -> Result<fasta::Repository, AlignmentError> {
    let records = fasta::io::Reader::new(reader)
        .records()
        .collect::<Result<Vec<_>, _>>()?;
    Ok(fasta::Repository::new(records))
}

fn read_cram_container(
    reader: &mut cram::io::Reader<Box<dyn BufRead>>,
    reference: &fasta::Repository,
    header: &sam::Header,
    container: &mut cram::io::reader::Container,
    queue: &mut VecDeque<RecordBuf>,
) -> io::Result<bool> {
    while reader.read_container(container)? > 0 {
        let compression_header = container.compression_header()?;
        for slice in container.slices() {
            let slice = slice?;
            let (core, external) = slice.decode_blocks()?;
            let records = slice.records(
                reference.clone(),
                header,
                &compression_header,
                &core,
                &external,
            )?;
            for record in &records {
                queue.push_back(RecordBuf::try_from_alignment_record(header, &record)?);
            }
        }
        if !queue.is_empty() {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Streaming reader of reads from SAM or BAM.
pub struct AlignmentReader {
    kind: Kind,
    inner: Inner,
    header: sam::Header,
    buf: RecordBuf,
    stats: AlignmentStats,
    filter: Filter,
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
        Self::with_reference(kind, reader, None)
    }

    /// As [`AlignmentReader::new`], with reference sequences for CRAM
    /// (ignored for SAM and BAM).
    pub fn with_reference(
        kind: Kind,
        reader: Box<dyn BufRead>,
        reference: Option<fasta::Repository>,
    ) -> Result<Self, AlignmentError> {
        let (inner, header) = match kind {
            Kind::Cram => {
                let mut r = cram::io::Reader::new(reader);
                let h = r.read_header()?;
                if let Some(repo) = &reference {
                    for (name, sq) in h.reference_sequences() {
                        let len = usize::from(sq.length());
                        match repo.get(name).transpose()? {
                            Some(seq) if seq.len() == len => {}
                            Some(seq) => {
                                return Err(AlignmentError(format!(
                                    "reference {name}: {} bases, the CRAM header says {len}",
                                    seq.len()
                                )));
                            }
                            None => {
                                return Err(AlignmentError(format!(
                                    "reference sequence {name} is missing from the reference FASTA"
                                )));
                            }
                        }
                    }
                }
                (
                    Inner::Cram {
                        reader: Box::new(r),
                        reference: reference.unwrap_or_default(),
                        container: Box::default(),
                        queue: VecDeque::new(),
                    },
                    h,
                )
            }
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
            filter: Filter::default(),
        })
    }

    /// Apply a record filter.
    pub fn with_filter(mut self, filter: Filter) -> Self {
        self.filter = filter;
        self
    }

    /// Whether the current (primary) record is removed by the filter.
    fn excluded(&mut self) -> bool {
        let flags = self.buf.flags();
        let f = &self.filter;
        let mapq = self.buf.mapping_quality().map_or(255, u8::from);
        let out = (f.exclude_duplicates && flags.is_duplicate())
            || (f.exclude_qcfail && flags.is_qc_fail())
            || mapq < f.min_mapq
            || f.read_group.as_ref().is_some_and(|rg| {
                !matches!(
                    self.buf.data().get(&sam::alignment::record::data::field::Tag::READ_GROUP),
                    Some(sam::alignment::record_buf::data::field::Value::String(v)) if v.as_slice() == rg.as_bytes()
                )
            });
        if out {
            self.stats.excluded += 1;
        }
        out
    }

    /// Container kind.
    pub fn kind(&self) -> Kind {
        self.kind
    }

    /// Record counts so far.
    pub fn stats(&self) -> AlignmentStats {
        self.stats
    }

    fn read_next(&mut self) -> Result<bool, AlignmentError> {
        let n = match &mut self.inner {
            Inner::Sam(r) => r.read_record_buf(&self.header, &mut self.buf)?,
            Inner::Bam(r) => r.read_record_buf(&self.header, &mut self.buf)?,
            Inner::Cram {
                reader,
                reference,
                container,
                queue,
            } => {
                // noodles-cram panics (instead of failing) when a slice
                // needs reference bases it cannot find; report an error.
                let header = &self.header;
                let filled = queue.is_empty().then(|| {
                    std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                        read_cram_container(reader, reference, header, container, queue)
                    }))
                    .unwrap_or_else(|_| {
                        Err(io::Error::other(
                            "CRAM decoding needs reference bases that were not supplied (use --reference)",
                        ))
                    })
                });
                if filled.transpose()? == Some(false) {
                    0
                } else {
                    self.buf = queue.pop_front().expect("filled");
                    1
                }
            }
        };
        if n > 0 {
            self.stats.records += 1;
        }
        Ok(n > 0)
    }

    /// Next alignment-position element (reference name, 0x00, 1-based
    /// position as 8-byte little-endian, strand byte) into `buf`:
    /// `Some(true)` for a mapped primary record, `Some(false)` for a skipped
    /// record (unmapped, secondary, supplementary), `None` at the end.
    pub fn next_position(
        &mut self,
        anchor: Anchor,
        buf: &mut Vec<u8>,
    ) -> Result<Option<bool>, AlignmentError> {
        if !self.read_next()? {
            return Ok(None);
        }
        let flags = self.buf.flags();
        if flags.is_secondary() {
            self.stats.secondary += 1;
            return Ok(Some(false));
        }
        if flags.is_supplementary() {
            self.stats.supplementary += 1;
            return Ok(Some(false));
        }
        if flags.is_unmapped() || self.excluded() {
            return Ok(Some(false));
        }
        let rec = self.stats.records;
        let bad = |m: &str| AlignmentError(format!("record {rec}: {m}"));
        let id = self
            .buf
            .reference_sequence_id()
            .ok_or_else(|| bad("mapped record without reference"))?;
        let (name, _) = self
            .header
            .reference_sequences()
            .get_index(id)
            .ok_or_else(|| bad("reference not in the header"))?;
        let start = usize::from(
            self.buf
                .alignment_start()
                .ok_or_else(|| bad("mapped record without POS"))?,
        ) as i64;
        let ops: &[sam::alignment::record::cigar::Op] = self.buf.cigar().as_ref();
        if ops.is_empty() {
            return Err(bad("mapped record without CIGAR"));
        }
        let reverse = flags.is_reverse_complemented();
        let pos = match anchor {
            Anchor::Leftmost => start,
            Anchor::FivePrime => five_prime(
                start,
                ops.iter().map(|o| (o.kind(), o.len() as i64)),
                reverse,
            ),
        };
        buf.clear();
        buf.extend_from_slice(name);
        buf.push(0);
        buf.extend_from_slice(&pos.to_le_bytes());
        buf.push(if reverse { b'-' } else { b'+' });
        Ok(Some(true))
    }

    /// Next fragment element into `buf`: for a properly paired (0x1, 0x2)
    /// primary READ1 record with both mates mapped, the unclipped 5' ends
    /// (reference name, 0x00, 1-based position as 8-byte little-endian,
    /// strand byte) of both mates in ascending order; the mate's end comes
    /// from RNEXT, PNEXT, FLAG 0x20 and its MC tag (`samtools fixmate -m`).
    /// `Some(true)` for an element, `Some(false)` for a skipped record
    /// (READ2, unpaired, not proper, unmapped, secondary, supplementary,
    /// filtered), `None` at the end. A candidate without MC is an error.
    pub fn next_fragment(&mut self, buf: &mut Vec<u8>) -> Result<Option<bool>, AlignmentError> {
        if !self.read_next()? {
            return Ok(None);
        }
        let flags = self.buf.flags();
        if flags.is_secondary() {
            self.stats.secondary += 1;
            return Ok(Some(false));
        }
        if flags.is_supplementary() {
            self.stats.supplementary += 1;
            return Ok(Some(false));
        }
        if !flags.is_segmented()
            || !flags.is_properly_segmented()
            || !flags.is_first_segment()
            || flags.is_unmapped()
            || flags.is_mate_unmapped()
            || self.excluded()
        {
            return Ok(Some(false));
        }
        let rec = self.stats.records;
        let bad = |m: &str| AlignmentError(format!("record {rec}: {m}"));
        let name_of = |id: Option<usize>| -> Result<&[u8], AlignmentError> {
            let id = id.ok_or_else(|| bad("mapped record without reference"))?;
            Ok(self
                .header
                .reference_sequences()
                .get_index(id)
                .ok_or_else(|| bad("reference not in the header"))?
                .0
                .as_ref())
        };
        let own_name = name_of(self.buf.reference_sequence_id())?;
        let mate_name = name_of(self.buf.mate_reference_sequence_id())?;
        let start = usize::from(
            self.buf
                .alignment_start()
                .ok_or_else(|| bad("mapped record without POS"))?,
        ) as i64;
        let ops: &[sam::alignment::record::cigar::Op] = self.buf.cigar().as_ref();
        if ops.is_empty() {
            return Err(bad("mapped record without CIGAR"));
        }
        let own = five_prime(
            start,
            ops.iter().map(|o| (o.kind(), o.len() as i64)),
            flags.is_reverse_complemented(),
        );
        let mate_start = usize::from(
            self.buf
                .mate_alignment_start()
                .ok_or_else(|| bad("paired record without PNEXT"))?,
        ) as i64;
        let mc = match self
            .buf
            .data()
            .get(&sam::alignment::record::data::field::Tag::MATE_CIGAR)
        {
            Some(sam::alignment::record_buf::data::field::Value::String(v)) => {
                parse_cigar(v.as_ref()).ok_or_else(|| bad("invalid MC tag"))?
            }
            _ => {
                return Err(bad(
                    "properly paired record without MC tag (run samtools fixmate -m)",
                ));
            }
        };
        let mate = five_prime(
            mate_start,
            mc.into_iter(),
            flags.is_mate_reverse_complemented(),
        );
        let mut a = (own_name, own, flags.is_reverse_complemented());
        let mut b = (mate_name, mate, flags.is_mate_reverse_complemented());
        if b < a {
            std::mem::swap(&mut a, &mut b);
        }
        buf.clear();
        for (n, p, rev) in [a, b] {
            buf.extend_from_slice(n);
            buf.push(0);
            buf.extend_from_slice(&p.to_le_bytes());
            buf.push(if rev { b'-' } else { b'+' });
        }
        Ok(Some(true))
    }

    /// Next alignment-record element into `buf`: for every mapped record
    /// (primary, secondary and supplementary alike), read name, 0x00,
    /// segment digit (`0` unpaired or unknown, `1` READ1, `2` READ2), 0x00,
    /// reference name, 0x00, 1-based POS as 8-byte little-endian, strand
    /// byte, canonical CIGAR text (`=` and `X` written as `M`, adjacent equal
    /// operations joined, zero-length operations dropped). `Some(false)` for
    /// an unmapped or filtered record, `None` at the end.
    pub fn next_alignment(&mut self, buf: &mut Vec<u8>) -> Result<Option<bool>, AlignmentError> {
        if !self.read_next()? {
            return Ok(None);
        }
        let flags = self.buf.flags();
        if flags.is_secondary() {
            self.stats.secondary += 1;
        }
        if flags.is_supplementary() {
            self.stats.supplementary += 1;
        }
        if flags.is_unmapped() || self.excluded() {
            return Ok(Some(false));
        }
        let rec = self.stats.records;
        let bad = |m: &str| AlignmentError(format!("record {rec}: {m}"));
        let id = self
            .buf
            .reference_sequence_id()
            .ok_or_else(|| bad("mapped record without reference"))?;
        let (rname, _) = self
            .header
            .reference_sequences()
            .get_index(id)
            .ok_or_else(|| bad("reference not in the header"))?;
        let pos = usize::from(
            self.buf
                .alignment_start()
                .ok_or_else(|| bad("mapped record without POS"))?,
        ) as i64;
        let ops: &[sam::alignment::record::cigar::Op] = self.buf.cigar().as_ref();
        if ops.is_empty() {
            return Err(bad("mapped record without CIGAR"));
        }
        let segment = match (
            flags.is_segmented(),
            flags.is_first_segment(),
            flags.is_last_segment(),
        ) {
            (true, true, false) => b'1',
            (true, false, true) => b'2',
            _ => b'0',
        };
        buf.clear();
        buf.extend_from_slice(self.buf.name().map(|n| n.as_ref()).unwrap_or(b"*"));
        buf.push(0);
        buf.push(segment);
        buf.push(0);
        buf.extend_from_slice(rname);
        buf.push(0);
        buf.extend_from_slice(&pos.to_le_bytes());
        buf.push(if flags.is_reverse_complemented() {
            b'-'
        } else {
            b'+'
        });
        let mut merged: Vec<(u8, usize)> = Vec::new();
        for o in ops {
            let c = match o.kind() {
                OpKind::Match | OpKind::SequenceMatch | OpKind::SequenceMismatch => b'M',
                OpKind::Insertion => b'I',
                OpKind::Deletion => b'D',
                OpKind::Skip => b'N',
                OpKind::SoftClip => b'S',
                OpKind::HardClip => b'H',
                OpKind::Pad => b'P',
            };
            if o.is_empty() {
                continue;
            }
            match merged.last_mut() {
                Some(last) if last.0 == c => last.1 += o.len(),
                _ => merged.push((c, o.len())),
            }
        }
        for (c, n) in merged {
            buf.extend_from_slice(n.to_string().as_bytes());
            buf.push(c);
        }
        Ok(Some(true))
    }

    /// Next read (skipping secondary and supplementary records); `false` at
    /// the end.
    pub fn next_record(&mut self, rec: &mut Record) -> Result<bool, AlignmentError> {
        loop {
            if !self.read_next()? {
                return Ok(false);
            }
            let flags = self.buf.flags();
            if flags.is_secondary() {
                self.stats.secondary += 1;
                continue;
            }
            if flags.is_supplementary() {
                self.stats.supplementary += 1;
                continue;
            }
            if self.excluded() {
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
