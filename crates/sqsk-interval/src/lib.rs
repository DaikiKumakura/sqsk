//! Genomic intervals from BED, GFF3 and GTF, and their exact union.
//!
//! Every interval is held as 0-based, half-open `[start, end)` on a contig
//! (BED coordinates); GFF3 and GTF rows (1-based, closed) are converted by
//! `start - 1`. [`IntervalUnion`] keeps the union of intervals as sorted,
//! disjoint, non-adjacent intervals per contig, so its covered length is
//! exact and unions, intersections and differences of unions stay exact.

#![forbid(unsafe_code)]

use std::borrow::Cow;
use std::collections::BTreeMap;
use std::fmt;
use std::io::BufRead;

/// Input error.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IntervalError(pub String);

impl fmt::Display for IntervalError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for IntervalError {}

fn err<T>(msg: impl Into<String>) -> Result<T, IntervalError> {
    Err(IntervalError(msg.into()))
}

/// Interval file format.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    /// BED (0-based, half-open; at least 3 tab-separated columns).
    Bed,
    /// GFF3 (1-based, closed; 9 columns, `key=value` attributes).
    Gff3,
    /// GTF / GFF2 (1-based, closed; 9 columns, `key "value";` attributes).
    Gtf,
}

impl Format {
    /// Media type recorded for the source.
    pub fn media_type(self) -> &'static str {
        match self {
            Self::Bed => "text/x-bed",
            Self::Gff3 => "text/x-gff3",
            Self::Gtf => "text/x-gtf",
        }
    }
}

/// One interval: contig and 0-based half-open coordinates.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Interval {
    /// Contig (sequence) name.
    pub contig: Vec<u8>,
    /// 0-based start (inclusive).
    pub start: u64,
    /// 0-based end (exclusive), `>= start`.
    pub end: u64,
    /// GFF3/GTF feature type (column 3); empty for BED.
    pub feature_type: Vec<u8>,
    /// GFF3/GTF attributes (column 9); empty for BED.
    pub attributes: Vec<u8>,
}

impl Interval {
    /// Canonical element encoding: contig bytes, 0x00, start and end as
    /// 8-byte little-endian integers (0-based, half-open).
    pub fn encode(&self, buf: &mut Vec<u8>) {
        buf.clear();
        buf.extend_from_slice(&self.contig);
        buf.push(0);
        buf.extend_from_slice(&self.start.to_le_bytes());
        buf.extend_from_slice(&self.end.to_le_bytes());
    }
}

/// Identifier of a GFF3/GTF feature: the GFF3 `ID` attribute, or for GTF
/// the `<type>_id` attribute (`gene_id` of a gene, `transcript_id` of a
/// transcript, `exon_id` of an exon). Values are taken verbatim (GFF3
/// percent-escapes are not decoded); `None` when absent or empty.
pub fn feature_id(format: Format, feature_type: &[u8], attributes: &[u8]) -> Option<Vec<u8>> {
    let id = match format {
        Format::Bed => return None,
        Format::Gff3 => attributes
            .split(|&c| c == b';')
            .find_map(|kv| kv.strip_prefix(b"ID=".as_slice()))?
            .to_vec(),
        Format::Gtf => {
            let mut key = feature_type.to_vec();
            key.extend_from_slice(b"_id");
            attributes.split(|&c| c == b';').find_map(|kv| {
                let kv = kv.trim_ascii();
                let rest = kv.strip_prefix(key.as_slice())?;
                let v = rest.strip_prefix(b" ".as_slice())?.trim_ascii();
                Some(
                    v.strip_prefix(b"\"")
                        .and_then(|v| v.strip_suffix(b"\""))
                        .unwrap_or(v)
                        .to_vec(),
                )
            })?
        }
    };
    (!id.is_empty()).then_some(id)
}

/// Counters of an [`IntervalReader`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct IntervalStats {
    /// Interval rows read.
    pub records: u64,
    /// Rows of zero length (BED `start == end`): records that cover no base.
    pub empty: u64,
}

/// Streaming reader of interval rows.
pub struct IntervalReader<R> {
    inner: R,
    format: Option<Format>,
    line: Vec<u8>,
    line_no: u64,
    done: bool,
    stats: IntervalStats,
}

fn is_gff3_header(line: &[u8]) -> bool {
    line.starts_with(b"##gff-version 3") || line.starts_with(b"##gff-version\t3")
}

fn parse_u64(field: &[u8]) -> Option<u64> {
    if field.is_empty() || !field.iter().all(u8::is_ascii_digit) {
        return None;
    }
    std::str::from_utf8(field).ok()?.parse().ok()
}

impl<R: BufRead> IntervalReader<R> {
    /// New reader; the format is taken from a `##gff-version 3` header or
    /// else from the first data row (integer columns 2 and 3: BED; otherwise
    /// 9 columns: GFF3 when the attributes hold `=` and no `"`, else GTF).
    pub fn new(inner: R) -> Self {
        Self {
            inner,
            format: None,
            line: Vec::new(),
            line_no: 0,
            done: false,
            stats: IntervalStats::default(),
        }
    }

    /// Format, once known (after the first row).
    pub fn format(&self) -> Option<Format> {
        self.format
    }

    /// Counters so far.
    pub fn stats(&self) -> IntervalStats {
        self.stats
    }

    fn detect(fields: &[&[u8]]) -> Option<Format> {
        if fields.len() >= 3 && parse_u64(fields[1]).is_some() && parse_u64(fields[2]).is_some() {
            return Some(Format::Bed);
        }
        if fields.len() == 9 && parse_u64(fields[3]).is_some() && parse_u64(fields[4]).is_some() {
            let attr = fields[8];
            let gff3 = attr.contains(&b'=') && !attr.contains(&b'"');
            return Some(if gff3 { Format::Gff3 } else { Format::Gtf });
        }
        None
    }

    /// Read the next interval into `out`; `false` at end of input.
    pub fn next_interval(&mut self, out: &mut Interval) -> Result<bool, IntervalError> {
        loop {
            if self.done {
                return Ok(false);
            }
            self.line.clear();
            let n = self
                .inner
                .read_until(b'\n', &mut self.line)
                .map_err(|e| IntervalError(e.to_string()))?;
            if n == 0 {
                self.done = true;
                return Ok(false);
            }
            self.line_no += 1;
            let at = self.line_no;
            let mut line = self.line.as_slice();
            if let Some(l) = line.strip_suffix(b"\n") {
                line = l;
            }
            if let Some(l) = line.strip_suffix(b"\r") {
                line = l;
            }
            if line.is_empty() {
                continue;
            }
            if line.starts_with(b"#") {
                if self.format.is_none() && is_gff3_header(line) {
                    self.format = Some(Format::Gff3);
                }
                // GFF3: a FASTA section ends the features.
                if self.format == Some(Format::Gff3) && line.starts_with(b"##FASTA") {
                    self.done = true;
                }
                continue;
            }
            let word = line.split(|&c| c == b' ' || c == b'\t').next();
            if self.format.is_none_or(|f| f == Format::Bed)
                && matches!(word, Some(b"track" | b"browser"))
            {
                continue;
            }
            let fields: Vec<&[u8]> = line.split(|&c| c == b'\t').collect();
            let format = match self.format {
                Some(f) => f,
                None => {
                    let f = Self::detect(&fields).ok_or_else(|| {
                        IntervalError(format!(
                            "line {at}: not a BED (chrom, start, end) or GFF3/GTF (9 columns) row"
                        ))
                    })?;
                    self.format = Some(f);
                    f
                }
            };
            out.feature_type.clear();
            out.attributes.clear();
            let (contig, start, end) = match format {
                Format::Bed => {
                    if fields.len() < 3 {
                        return err(format!("line {at}: BED rows need 3 tab-separated columns"));
                    }
                    let (Some(s), Some(e)) = (parse_u64(fields[1]), parse_u64(fields[2])) else {
                        return err(format!(
                            "line {at}: BED start and end must be non-negative integers"
                        ));
                    };
                    if s > e {
                        return err(format!("line {at}: BED start {s} is after end {e}"));
                    }
                    (fields[0], s, e)
                }
                Format::Gff3 | Format::Gtf => {
                    if fields.len() != 9 {
                        return err(format!(
                            "line {at}: GFF3/GTF rows need 9 tab-separated columns"
                        ));
                    }
                    let (Some(s), Some(e)) = (parse_u64(fields[3]), parse_u64(fields[4])) else {
                        return err(format!(
                            "line {at}: GFF3/GTF start and end must be integers"
                        ));
                    };
                    if s == 0 || s > e {
                        return err(format!(
                            "line {at}: GFF3/GTF needs 1 <= start <= end (got {s}..{e})"
                        ));
                    }
                    out.feature_type.extend_from_slice(fields[2]);
                    out.attributes.extend_from_slice(fields[8]);
                    (fields[0], s - 1, e)
                }
            };
            if contig.is_empty() {
                return err(format!("line {at}: empty contig name"));
            }
            out.contig.clear();
            out.contig.extend_from_slice(contig);
            out.start = start;
            out.end = end;
            self.stats.records += 1;
            if start == end {
                self.stats.empty += 1;
            }
            return Ok(true);
        }
    }
}

/// A contig name and its canonical `[start, end)` intervals.
pub type ContigIntervals = (Vec<u8>, Vec<(u64, u64)>);

/// Exact union of intervals: per contig (in byte order), sorted, disjoint,
/// non-adjacent `[start, end)` intervals. Adjacent intervals (one ending
/// where the next starts) are joined, as `bedtools merge` does.
#[derive(Debug, Clone, Default)]
pub struct IntervalUnion {
    contigs: BTreeMap<Vec<u8>, Vec<(u64, u64)>>,
    /// Intervals added since the last normalisation.
    pending: usize,
}

impl PartialEq for IntervalUnion {
    fn eq(&self, other: &Self) -> bool {
        self.canonical().contigs == other.canonical().contigs
    }
}

fn normalize(v: &mut Vec<(u64, u64)>) {
    v.sort_unstable();
    let mut out: Vec<(u64, u64)> = Vec::with_capacity(v.len());
    for &(s, e) in v.iter() {
        match out.last_mut() {
            Some(last) if s <= last.1 => last.1 = last.1.max(e),
            _ => out.push((s, e)),
        }
    }
    *v = out;
}

impl IntervalUnion {
    /// Empty union.
    pub fn new() -> Self {
        Self::default()
    }

    /// From canonical parts (as written by [`IntervalUnion::contigs`]);
    /// rejects unsorted contigs, empty names and intervals that are empty,
    /// unsorted, overlapping or adjacent.
    pub fn from_parts(parts: Vec<ContigIntervals>) -> Result<Self, IntervalError> {
        let mut contigs = BTreeMap::new();
        let mut prev: Option<Vec<u8>> = None;
        for (name, iv) in parts {
            if name.is_empty() || prev.as_ref().is_some_and(|p| *p >= name) {
                return err("contigs must be non-empty and strictly ascending");
            }
            if iv.is_empty() {
                return err("a contig without intervals");
            }
            let mut last_end: Option<u64> = None;
            for &(s, e) in &iv {
                if s >= e || last_end.is_some_and(|l| s <= l) {
                    return err("intervals must be non-empty, sorted, disjoint and non-adjacent");
                }
                last_end = Some(e);
            }
            prev = Some(name.clone());
            contigs.insert(name, iv);
        }
        Ok(Self {
            contigs,
            pending: 0,
        })
    }

    /// Add `[start, end)` on `contig`; empty intervals cover nothing and are
    /// ignored.
    pub fn add(&mut self, contig: &[u8], start: u64, end: u64) {
        if start >= end {
            return;
        }
        match self.contigs.get_mut(contig) {
            Some(v) => v.push((start, end)),
            None => {
                self.contigs.insert(contig.to_vec(), vec![(start, end)]);
            }
        }
        self.pending += 1;
        if self.pending > 1 << 20 {
            self.normalize();
        }
    }

    /// Bring the representation to canonical form.
    pub fn normalize(&mut self) {
        if self.pending > 0 {
            self.contigs.values_mut().for_each(normalize);
            self.pending = 0;
        }
    }

    fn canonical(&self) -> Cow<'_, Self> {
        if self.pending == 0 {
            Cow::Borrowed(self)
        } else {
            let mut c = self.clone();
            c.normalize();
            Cow::Owned(c)
        }
    }

    /// Canonical contigs and intervals.
    pub fn contigs(&self) -> Vec<ContigIntervals> {
        self.canonical()
            .contigs
            .iter()
            .map(|(k, v)| (k.clone(), v.clone()))
            .collect()
    }

    /// Number of covered bases (distinct genomic positions), exact.
    pub fn covered_bases(&self) -> u64 {
        self.canonical()
            .contigs
            .values()
            .flatten()
            .map(|(s, e)| e - s)
            .sum()
    }

    /// Number of merged intervals.
    pub fn interval_count(&self) -> u64 {
        self.canonical()
            .contigs
            .values()
            .map(|v| v.len() as u64)
            .sum()
    }

    /// Number of contigs with covered bases.
    pub fn contig_count(&self) -> u64 {
        self.contigs.len() as u64
    }

    /// Union with `other` (in place).
    pub fn merge(&mut self, other: &Self) {
        for (k, v) in &other.contigs {
            self.contigs
                .entry(k.clone())
                .or_default()
                .extend_from_slice(v);
            self.pending += v.len();
        }
        self.normalize();
    }

    fn combine(&self, other: &Self, keep: impl Fn(bool, bool) -> bool) -> Self {
        let (a, b) = (self.canonical(), other.canonical());
        let mut contigs = BTreeMap::new();
        let names: std::collections::BTreeSet<&Vec<u8>> =
            a.contigs.keys().chain(b.contigs.keys()).collect();
        let empty = Vec::new();
        for name in names {
            let x = a.contigs.get(name).unwrap_or(&empty);
            let y = b.contigs.get(name).unwrap_or(&empty);
            // Sweep over boundary points; `keep` decides coverage per segment.
            let mut points: Vec<u64> = x.iter().chain(y).flat_map(|&(s, e)| [s, e]).collect();
            points.sort_unstable();
            points.dedup();
            let (mut i, mut j) = (0, 0);
            let mut out: Vec<(u64, u64)> = Vec::new();
            for w in points.windows(2) {
                let (s, e) = (w[0], w[1]);
                while i < x.len() && x[i].1 <= s {
                    i += 1;
                }
                while j < y.len() && y[j].1 <= s {
                    j += 1;
                }
                let in_x = i < x.len() && x[i].0 <= s;
                let in_y = j < y.len() && y[j].0 <= s;
                if keep(in_x, in_y) {
                    match out.last_mut() {
                        Some(last) if last.1 == s => last.1 = e,
                        _ => out.push((s, e)),
                    }
                }
            }
            if !out.is_empty() {
                contigs.insert(name.clone(), out);
            }
        }
        Self {
            contigs,
            pending: 0,
        }
    }

    /// Exact intersection `A ∩ B`.
    pub fn intersection(&self, other: &Self) -> Self {
        self.combine(other, |a, b| a && b)
    }

    /// Exact difference `A \ B`.
    pub fn difference(&self, other: &Self) -> Self {
        self.combine(other, |a, b| a && !b)
    }
}
