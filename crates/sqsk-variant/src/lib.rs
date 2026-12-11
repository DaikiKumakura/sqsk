//! VCF/BCF input and allele normalisation (ADR-0023).
//!
//! Each record is split into one biallelic allele per ALT (as `bcftools norm
//! -m-any`). Each allele is then normalised:
//! - with a reference FASTA: REF is checked against the reference (a
//!   mismatch is an error, as `bcftools norm -c e`), then the allele is
//!   trimmed and left-aligned (Tan, Abecasis and Kang 2015), as `bcftools
//!   norm -f`;
//! - without one (trim-only): common trailing then leading bases are
//!   removed while both alleles keep at least one base; no left shift.
//!
//! Missing (`.`), overlapping-deletion (`*`), symbolic (`<...>`) and
//! breakend alleles have no sequence-level identity here; they are skipped
//! and counted.

#![forbid(unsafe_code)]

pub mod vrs;

use noodles_bcf as bcf;
use noodles_vcf as vcf;
use sqsk_hash::Sha256Stream;
use std::collections::HashMap;
use std::fmt;
use std::io::{self, BufRead};
use vcf::variant::RecordBuf;

/// Variant container kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    /// Text VCF.
    Vcf,
    /// BCF (after BGZF decompression).
    Bcf,
}

impl Kind {
    /// Media type used in metadata.
    pub fn media_type(self) -> &'static str {
        match self {
            Self::Vcf => "text/x-vcf",
            Self::Bcf => "application/x-bcf",
        }
    }
}

/// Recognise decompressed VCF (`##fileformat=VCF`) or BCF (`BCF\x02`).
pub fn sniff(head: &[u8]) -> Option<Kind> {
    if head.starts_with(b"BCF\x02") {
        Some(Kind::Bcf)
    } else if head.starts_with(b"##fileformat=VCF") {
        Some(Kind::Vcf)
    } else {
        None
    }
}

/// Error reading or normalising variants.
#[derive(Debug)]
pub struct VariantError(pub String);

impl fmt::Display for VariantError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for VariantError {}

impl From<io::Error> for VariantError {
    fn from(e: io::Error) -> Self {
        // Keep the causes (noodles reports "invalid record" with the reason
        // in its source chain).
        let mut msg = e.to_string();
        let mut src = std::error::Error::source(&e);
        while let Some(s) = src {
            msg.push_str(": ");
            msg.push_str(&s.to_string());
            src = s.source();
        }
        Self(msg)
    }
}

/// Reference sequences by name (first header token), upper case.
#[derive(Debug, Clone, Default)]
pub struct Reference {
    contigs: HashMap<String, Vec<u8>>,
    digest: String,
}

impl Reference {
    /// Read a FASTA reference. Its digest is the SHA-256 of
    /// `>name\nSEQUENCE\n` per contig in file order (names and upper-case
    /// sequences only), so line wrapping, descriptions, case and
    /// compression do not change it.
    pub fn from_fasta(reader: Box<dyn BufRead>) -> Result<Self, VariantError> {
        let mut r = sqsk_fastx::Reader::new(reader);
        let mut rec = sqsk_fastx::Record::default();
        let mut contigs = HashMap::new();
        let mut h = Sha256Stream::new();
        while r
            .next_record(&mut rec)
            .map_err(|e| VariantError(format!("reference: {e}")))?
        {
            let name = String::from_utf8_lossy(rec.id()).into_owned();
            let seq = rec.seq.to_ascii_uppercase();
            h.update(b">");
            h.update(name.as_bytes());
            h.update(b"\n");
            h.update(&seq);
            h.update(b"\n");
            if contigs.insert(name.clone(), seq).is_some() {
                return Err(VariantError(format!(
                    "reference: duplicate sequence {name}"
                )));
            }
        }
        if contigs.is_empty() {
            return Err(VariantError("reference: no sequences".into()));
        }
        let digest = h.finalize().iter().map(|b| format!("{b:02x}")).collect();
        Ok(Self { contigs, digest })
    }

    /// SHA-256 (hex) of the canonical sequence content.
    pub fn digest(&self) -> &str {
        &self.digest
    }

    /// Sequence of a contig (upper case), if present.
    pub fn sequence(&self, name: &str) -> Option<&[u8]> {
        self.contigs.get(name).map(Vec::as_slice)
    }

    fn contig(&self, name: &str) -> Result<&[u8], VariantError> {
        self.contigs
            .get(name)
            .map(Vec::as_slice)
            .ok_or_else(|| VariantError(format!("contig {name} not in the reference")))
    }
}

/// A normalised biallelic allele.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Allele {
    /// Contig name.
    pub contig: String,
    /// 1-based position of the first REF base.
    pub pos: u64,
    /// Reference allele (upper case).
    pub reference: Vec<u8>,
    /// Alternate allele (upper case).
    pub alternate: Vec<u8>,
    /// 1-based index of this ALT in its record (genotype allele number).
    pub alt_index: usize,
}

impl Allele {
    /// Element encoding: contig, 0x00, position (8-byte little-endian),
    /// REF, 0x00, ALT.
    pub fn encode(&self, buf: &mut Vec<u8>) {
        buf.clear();
        buf.extend_from_slice(self.contig.as_bytes());
        buf.push(0);
        buf.extend_from_slice(&self.pos.to_le_bytes());
        buf.extend_from_slice(&self.reference);
        buf.push(0);
        buf.extend_from_slice(&self.alternate);
    }
}

fn is_sequence(a: &str) -> bool {
    !a.is_empty() && a.bytes().all(|b| b"ACGTNacgtn".contains(&b))
}

/// Normalise one biallelic allele. With `contig`, REF is checked and the
/// allele left-aligned; without, it is trimmed only.
pub fn normalize(
    mut pos: u64,
    reference: &[u8],
    alternate: &[u8],
    contig: Option<&[u8]>,
) -> Result<(u64, Vec<u8>, Vec<u8>), VariantError> {
    let mut r = reference.to_ascii_uppercase();
    let mut a = alternate.to_ascii_uppercase();
    if let Some(seq) = contig {
        let start = (pos as usize)
            .checked_sub(1)
            .ok_or_else(|| VariantError("position 0".into()))?;
        let found = seq.get(start..start + r.len());
        if found != Some(&r[..]) {
            return Err(VariantError(format!(
                "REF {} at {pos} does not match the reference ({})",
                String::from_utf8_lossy(&r),
                found.map_or("beyond the sequence end".into(), |f| {
                    String::from_utf8_lossy(f).into_owned()
                })
            )));
        }
        loop {
            let mut changed = false;
            if !r.is_empty() && !a.is_empty() && r.last() == a.last() {
                r.pop();
                a.pop();
                changed = true;
            }
            if r.is_empty() || a.is_empty() {
                if pos > 1 {
                    pos -= 1;
                    let b = seq[pos as usize - 1];
                    r.insert(0, b);
                    a.insert(0, b);
                    changed = true;
                } else {
                    // At the contig start: pad with the following base.
                    let b = seq[r.len()];
                    r.push(b);
                    a.push(b);
                    break;
                }
            }
            if !changed {
                break;
            }
        }
    } else {
        while r.len() > 1 && a.len() > 1 && r.last() == a.last() {
            r.pop();
            a.pop();
        }
    }
    while r.len() > 1 && a.len() > 1 && r[0] == a[0] {
        r.remove(0);
        a.remove(0);
        pos += 1;
    }
    Ok((pos, r, a))
}

enum Inner {
    Vcf(vcf::io::Reader<Box<dyn BufRead>>),
    Bcf(bcf::io::Reader<Box<dyn BufRead>>),
}

/// Counts of records and alleles.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct VariantStats {
    /// Records read.
    pub records: u64,
    /// Alleles emitted.
    pub alleles: u64,
    /// Alleles skipped (missing, `*`, symbolic, breakend).
    pub skipped: u64,
}

/// Genotype of one sample relative to one split allele (ADR-0024): each
/// called allele is written `0` (reference), `1` (this ALT), `o` (another
/// ALT of the record) or `.` (missing). Phased genotypes keep their order
/// and use `|`; unphased ones are sorted (`0` < `1` < `o` < `.`) and use
/// `/`. A haploid call is a single symbol.
pub fn genotype_text(alleles: &[Option<usize>], phased: bool, alt_index: usize) -> String {
    let mut sym: Vec<u8> = alleles
        .iter()
        .map(|a| match a {
            None => b'.',
            Some(0) => b'0',
            Some(i) if *i == alt_index => b'1',
            Some(_) => b'o',
        })
        .collect();
    let rank = |c: &u8| match c {
        b'0' => 0,
        b'1' => 1,
        b'o' => 2,
        _ => 3,
    };
    if !phased {
        sym.sort_by_key(rank);
    }
    let sep = if phased { "|" } else { "/" };
    sym.iter()
        .map(|&c| (c as char).to_string())
        .collect::<Vec<_>>()
        .join(sep)
}

/// Streaming reader of normalised alleles from VCF or BCF.
pub struct VariantReader {
    inner: Inner,
    header: vcf::Header,
    buf: RecordBuf,
    pending: Vec<Allele>,
    stats: VariantStats,
    /// refget accessions of reference contigs, computed once.
    refget: HashMap<String, String>,
}

impl VariantReader {
    /// Open decompressed VCF or BCF content and read its header.
    pub fn new(kind: Kind, reader: Box<dyn BufRead>) -> Result<Self, VariantError> {
        let (inner, header) = match kind {
            Kind::Vcf => {
                let mut r = vcf::io::Reader::new(reader);
                let h = r.read_header()?;
                (Inner::Vcf(r), h)
            }
            Kind::Bcf => {
                let mut r = bcf::io::Reader::from(reader);
                let h = r.read_header()?;
                (Inner::Bcf(r), h)
            }
        };
        Ok(Self {
            inner,
            header,
            buf: RecordBuf::default(),
            pending: Vec::new(),
            refget: HashMap::new(),
            stats: VariantStats::default(),
        })
    }

    /// Sample genotypes of the record of the allele last returned by
    /// [`Self::next_allele`], as `(sample name, genotype text)`; a GT
    /// written `.` is the missing call `.`; records without GT give none. Allele numbers outside the record
    /// are an error.
    pub fn genotypes(&self, allele: &Allele) -> Result<Vec<(String, String)>, VariantError> {
        let names = self.header.sample_names();
        let n_alt = self.buf.alternate_bases().as_ref().len();
        let mut out = Vec::new();
        for (name, sample) in names.iter().zip(self.buf.samples().values()) {
            let has_gt = self.buf.samples().keys().as_ref().iter().any(|k| k == "GT");
            let v = match sample.get("GT") {
                None | Some(None) if !has_gt => continue, // no GT field
                None | Some(None) => {
                    // A GT written as a bare `.`: a missing (haploid) call.
                    out.push((name.clone(), ".".to_string()));
                    continue;
                }
                Some(Some(v)) => v,
            };
            let vcf::variant::record_buf::samples::sample::Value::Genotype(g) = v else {
                return Err(VariantError(format!(
                    "record {}: GT of {name} is not a genotype",
                    self.stats.records
                )));
            };
            let gt = g.as_ref();
            if gt.is_empty() {
                continue;
            }
            let alleles: Vec<Option<usize>> = gt.iter().map(|a| a.position()).collect();
            if let Some(bad) = alleles.iter().flatten().find(|&&i| i > n_alt) {
                return Err(VariantError(format!(
                    "record {}: GT of {name} refers to allele {bad} of {n_alt}",
                    self.stats.records
                )));
            }
            let phased = gt.len() > 1
                && gt[1..].iter().all(|a| {
                    a.phasing()
                        == vcf::variant::record::samples::series::value::genotype::Phasing::Phased
                });
            out.push((
                name.clone(),
                genotype_text(&alleles, phased, allele.alt_index),
            ));
        }
        Ok(out)
    }

    /// Counts so far.
    pub fn stats(&self) -> VariantStats {
        self.stats
    }

    /// Next normalised allele, or `None` at the end.
    pub fn next_allele(
        &mut self,
        reference: Option<&Reference>,
    ) -> Result<Option<Allele>, VariantError> {
        loop {
            if let Some(a) = self.pending.pop() {
                self.stats.alleles += 1;
                return Ok(Some(a));
            }
            let n = match &mut self.inner {
                Inner::Vcf(r) => r.read_record_buf(&self.header, &mut self.buf)?,
                Inner::Bcf(r) => r.read_record_buf(&self.header, &mut self.buf)?,
            };
            if n == 0 {
                return Ok(None);
            }
            self.stats.records += 1;
            let rec = self.stats.records;
            let bad = |m: String| VariantError(format!("record {rec}: {m}"));
            let contig = self.buf.reference_sequence_name().to_string();
            let pos = self
                .buf
                .variant_start()
                .map(|p| usize::from(p) as u64)
                .ok_or_else(|| bad("no position".into()))?;
            let refb = self.buf.reference_bases().to_string();
            if !is_sequence(&refb) {
                return Err(bad(format!("REF {refb:?} is not a nucleotide sequence")));
            }
            let seq = match reference {
                Some(r) => Some(r.contig(&contig).map_err(|e| bad(e.0))?),
                None => None,
            };
            let mut out = Vec::new();
            for (i, alt) in self.buf.alternate_bases().as_ref().iter().enumerate() {
                let alt_index = i + 1;
                let Some(alt) = alt.as_deref() else {
                    self.stats.skipped += 1;
                    continue;
                };
                if alt == "*"
                    || alt == "."
                    || alt.starts_with('<')
                    || alt.contains(['[', ']'])
                    || alt.starts_with('.')
                    || alt.ends_with('.')
                {
                    self.stats.skipped += 1;
                    continue;
                }
                if !is_sequence(alt) {
                    return Err(bad(format!("ALT {alt:?} is not a nucleotide sequence")));
                }
                let (p, r, a) =
                    normalize(pos, refb.as_bytes(), alt.as_bytes(), seq).map_err(|e| bad(e.0))?;
                out.push(Allele {
                    contig: contig.clone(),
                    pos: p,
                    reference: r,
                    alternate: a,
                    alt_index,
                });
            }
            if self.buf.alternate_bases().as_ref().is_empty() {
                self.stats.skipped += 1;
            }
            out.reverse();
            self.pending = out;
        }
    }

    /// VRS 2.0 allele identifiers (`ga4gh:VA.`) of the sequence ALTs of
    /// the next record (ADR-0031), or `None` at the end. REF must match the
    /// reference; ALTs skipped by [`VariantReader::next_allele`] are skipped
    /// here too and counted in `stats.skipped`.
    pub fn next_vrs_record(
        &mut self,
        reference: &Reference,
    ) -> Result<Option<Vec<String>>, VariantError> {
        let n = match &mut self.inner {
            Inner::Vcf(r) => r.read_record_buf(&self.header, &mut self.buf)?,
            Inner::Bcf(r) => r.read_record_buf(&self.header, &mut self.buf)?,
        };
        if n == 0 {
            return Ok(None);
        }
        self.stats.records += 1;
        let rec = self.stats.records;
        let bad = |m: String| VariantError(format!("record {rec}: {m}"));
        let contig = self.buf.reference_sequence_name().to_string();
        let pos = self
            .buf
            .variant_start()
            .map(|p| usize::from(p) as u64)
            .ok_or_else(|| bad("no position".into()))?;
        let refb = self.buf.reference_bases().to_ascii_uppercase();
        if !is_sequence(&refb) {
            return Err(bad(format!("REF {refb:?} is not a nucleotide sequence")));
        }
        let seq = reference.contig(&contig).map_err(|e| bad(e.0))?;
        let (start, end) = (pos - 1, pos - 1 + refb.len() as u64);
        if seq.get(start as usize..end as usize) != Some(refb.as_bytes()) {
            return Err(bad(format!(
                "REF {refb} does not match the reference at {contig}:{pos}"
            )));
        }
        let accession = self
            .refget
            .entry(contig.clone())
            .or_insert_with(|| vrs::refget_accession(seq))
            .clone();
        let mut out = Vec::new();
        for alt in self.buf.alternate_bases().as_ref() {
            let Some(alt) = alt.as_deref() else {
                self.stats.skipped += 1;
                continue;
            };
            if alt == "*"
                || alt == "."
                || alt.starts_with('<')
                || alt.contains(['[', ']'])
                || alt.starts_with('.')
                || alt.ends_with('.')
            {
                self.stats.skipped += 1;
                continue;
            }
            if !is_sequence(alt) {
                return Err(bad(format!("ALT {alt:?} is not a nucleotide sequence")));
            }
            let alt = alt.to_ascii_uppercase();
            out.push(vrs::allele_id(seq, &accession, start, end, alt.as_bytes()));
        }
        self.stats.alleles += out.len() as u64;
        Ok(Some(out))
    }

    /// Structural-variant elements of the next record (ADR-0030), or `None`
    /// at the end. Sequence alleles are ignored; symbolic and breakend
    /// alleles that cannot be given an exact identity are counted in
    /// `stats.skipped`:
    /// - symbolic `<TYPE...>` (not `<*>`/`<NON_REF>`): contig, 0x00, POS,
    ///   ALT text, 0x00, END (8-byte little-endian each); END from INFO/END,
    ///   else POS + |SVLEN|; `<INS...>` uses SVLEN as its "END" field;
    ///   skipped when IMPRECISE, CIPOS or CIEND is present or the extent is
    ///   unknown;
    /// - breakend `t[p[`, `t]p]`, `]p]t`, `[p[t` with a single base `t`: the
    ///   junction as its two sides (contig, 0x00, position, orientation
    ///   `+` sequence kept left of the position / `-` kept right), sorted,
    ///   so both mate records give one element; skipped when IMPRECISE or
    ///   with inserted bases.
    pub fn next_sv_record(&mut self) -> Result<Option<Vec<Vec<u8>>>, VariantError> {
        let n = match &mut self.inner {
            Inner::Vcf(r) => r.read_record_buf(&self.header, &mut self.buf)?,
            Inner::Bcf(r) => r.read_record_buf(&self.header, &mut self.buf)?,
        };
        if n == 0 {
            return Ok(None);
        }
        self.stats.records += 1;
        let rec = self.stats.records;
        let bad = |m: String| VariantError(format!("record {rec}: {m}"));
        use vcf::variant::record_buf::info::field::Value as V;
        use vcf::variant::record_buf::info::field::value::Array as A;
        let info = self.buf.info();
        let has = |k: &str| info.get(k).is_some();
        let int = |k: &str, alt: usize| -> Option<i64> {
            match info.get(k)?? {
                V::Integer(n) => Some(i64::from(*n)),
                V::Array(A::Integer(v)) => {
                    v.get(alt).or(v.first()).copied().flatten().map(i64::from)
                }
                _ => None,
            }
        };
        let imprecise = has("IMPRECISE") || has("CIPOS") || has("CIEND");
        let contig = self.buf.reference_sequence_name().to_string();
        let pos = self
            .buf
            .variant_start()
            .map(|p| usize::from(p) as i64)
            .ok_or_else(|| bad("no position".into()))?;
        let mut out = Vec::new();
        let alts: Vec<String> = self
            .buf
            .alternate_bases()
            .as_ref()
            .iter()
            .map(|a| a.clone().unwrap_or_default())
            .collect();
        for (i, alt) in alts.iter().enumerate() {
            let alt = alt.as_str();
            if let Some(body) = alt.strip_prefix('<').and_then(|a| a.strip_suffix('>')) {
                if body == "*" || body == "NON_REF" {
                    continue;
                }
                let ins = body.starts_with("INS");
                let end = if ins {
                    int("SVLEN", i).map(i64::abs)
                } else {
                    int("END", i).or_else(|| int("SVLEN", i).map(|l| pos + l.abs()))
                };
                match end {
                    Some(end) if !imprecise && (ins || end >= pos) => {
                        let mut e = Vec::new();
                        e.extend_from_slice(contig.as_bytes());
                        e.push(0);
                        e.extend_from_slice(&pos.to_le_bytes());
                        e.extend_from_slice(alt.as_bytes());
                        e.push(0);
                        e.extend_from_slice(&end.to_le_bytes());
                        out.push(e);
                    }
                    _ => self.stats.skipped += 1,
                }
                continue;
            }
            if alt.contains(['[', ']']) {
                match parse_breakend(alt) {
                    Some((t, mate, mpos, own_left, mate_left)) if !imprecise && t.len() == 1 => {
                        let a = (contig.as_bytes().to_vec(), pos, own_left);
                        let b = (mate.as_bytes().to_vec(), mpos, mate_left);
                        let (a, b) = if b < a { (b, a) } else { (a, b) };
                        let mut e = b"BND\0".to_vec();
                        for (c, p, left) in [a, b] {
                            e.extend_from_slice(&c);
                            e.push(0);
                            e.extend_from_slice(&p.to_le_bytes());
                            e.push(if left { b'+' } else { b'-' });
                        }
                        out.push(e);
                    }
                    Some(_) => self.stats.skipped += 1,
                    None => return Err(bad(format!("malformed breakend ALT {alt:?}"))),
                }
            }
        }
        self.stats.alleles += out.len() as u64;
        Ok(Some(out))
    }
}

/// Parse a breakend ALT into (local bases, mate contig, mate position,
/// whether the local sequence is kept left of POS, whether the mate's
/// sequence is kept left of its position). VCF 4.3 section 5.4:
/// `t[p[` local left, mate right; `t]p]` local left, mate left (reverse
/// complemented); `]p]t` local right, mate left; `[p[t` local right, mate
/// right (reverse complemented).
fn parse_breakend(alt: &str) -> Option<(&str, &str, i64, bool, bool)> {
    let b = alt.find(['[', ']'])?;
    let br = alt.as_bytes()[b] as char;
    let close = b + 1 + alt[b + 1..].find(br)?;
    let inner = &alt[b + 1..close];
    let (mate, mpos) = inner.rsplit_once(':')?;
    let mpos: i64 = mpos.parse().ok().filter(|&p| p >= 1)?;
    if mate.is_empty() {
        return None;
    }
    let (before, after) = (&alt[..b], &alt[close + 1..]);
    match (before.is_empty(), after.is_empty()) {
        (false, true) => Some((before, mate, mpos, true, br == ']')),
        (true, false) => Some((after, mate, mpos, false, br == ']')),
        _ => None,
    }
}
