//! GA4GH VRS 2.0 allele identifiers (ADR-0031), following vrs-python 2.3.3:
//! fully-justified normalisation (VOCA), reference length expressions, and
//! computed identifiers (`ga4gh:VA.` + sha512t24u of the canonical JSON
//! digest serialisation, with the location replaced by its digest).

use sha2::{Digest, Sha512};

/// base64url (with padding, as Python's `urlsafe_b64encode`) of the first
/// 24 bytes of SHA-512: 32 characters, no padding needed.
pub fn sha512t24u(blob: &[u8]) -> String {
    const A: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789-_";
    let d = Sha512::digest(blob);
    let mut out = String::with_capacity(32);
    for c in d[..24].chunks(3) {
        let n = (u32::from(c[0]) << 16) | (u32::from(c[1]) << 8) | u32::from(c[2]);
        for s in [18, 12, 6, 0] {
            out.push(A[((n >> s) & 63) as usize] as char);
        }
    }
    out
}

/// refget accession `SQ.<sha512t24u>` of an (upper-case) sequence.
pub fn refget_accession(seq: &[u8]) -> String {
    format!("SQ.{}", sha512t24u(seq))
}

/// Normalised VRS allele state.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum State {
    /// Literal sequence.
    Literal(Vec<u8>),
    /// Reference length expression (length, repeat subunit length).
    ReferenceLength(u64, u64),
}

fn roll_left(seq: &[u8], alleles: &[&[u8]], ref_pos: i64, bound: i64) -> i64 {
    let mut d = 0i64;
    while d <= ref_pos - bound
        && !alleles.iter().any(|a| {
            !a.is_empty() && {
                let n = a.len() as i64;
                a[((-(d + 1)) % n + n) as usize % a.len()] != seq[(ref_pos - d) as usize]
            }
        })
    {
        d += 1;
    }
    d
}

fn roll_right(seq: &[u8], alleles: &[&[u8]], ref_pos: i64, bound: i64) -> i64 {
    let mut d = 0i64;
    while d <= bound - ref_pos
        && !alleles
            .iter()
            .any(|a| !a.is_empty() && a[(d as usize) % a.len()] != seq[(ref_pos + d) as usize])
    {
        d += 1;
    }
    d
}

fn factors_desc(n: u64) -> Vec<u64> {
    let (mut hi, mut lo) = (Vec::new(), Vec::new());
    let mut i = 1;
    while i * i <= n {
        if n.is_multiple_of(i) {
            hi.push(n / i);
            if n / i != i {
                lo.push(i);
            }
        }
        i += 1;
    }
    hi.extend(lo.into_iter().rev());
    hi
}

/// Fully-justified normalisation of `alt` replacing `seq[start..end]`
/// (0-based interbase): the normalised interval and state.
pub fn normalize(seq: &[u8], start: u64, end: u64, alt: &[u8]) -> ((u64, u64), State) {
    let refa = &seq[start as usize..end as usize];
    if refa == alt {
        let l = alt.len() as u64;
        return ((start, end), State::ReferenceLength(l, l));
    }
    // Trim common prefix, then suffix (bioutils trim_left, trim_right).
    let (mut r, mut a) = (refa, alt);
    let mut s = start;
    let mut e = end;
    let p = r.iter().zip(a).take_while(|(x, y)| x == y).count();
    r = &r[p..];
    a = &a[p..];
    s += p as u64;
    let q = r
        .iter()
        .rev()
        .zip(a.iter().rev())
        .take_while(|(x, y)| x == y)
        .count();
    r = &r[..r.len() - q];
    a = &a[..a.len() - q];
    e -= q as u64;
    let seed = if r.is_empty() { a.len() } else { r.len() } as u64;
    if !r.is_empty() && !a.is_empty() {
        return ((s, e), State::Literal(a.to_vec()));
    }
    let alleles = [r, a];
    let ld = roll_left(seq, &alleles, s as i64 - 1, 0);
    let rd = roll_right(seq, &alleles, e as i64, seq.len() as i64 - 1);
    let (ns, ne) = (s - ld as u64, e + rd as u64);
    let lseq = &seq[ns as usize..s as usize];
    let rseq = &seq[e as usize..ne as usize];
    let ext_ref = &seq[ns as usize..ne as usize];
    let ext_alt: Vec<u8> = [lseq, a, rseq].concat();
    let (lr, la) = (ext_ref.len() as u64, ext_alt.len() as u64);
    if ext_ref.is_empty() {
        return ((ns, ne), State::Literal(ext_alt));
    }
    if la < lr {
        return ((ns, ne), State::ReferenceLength(la, seed));
    }
    if la > lr {
        for cycle in factors_desc(seed) {
            if cycle > lr {
                continue;
            }
            let cs = (lr - cycle) as usize;
            let tmpl = &ext_ref[cs..];
            let ok = ext_alt[ext_ref.len()..]
                .iter()
                .enumerate()
                .all(|(i, c)| *c == tmpl[i % tmpl.len()]);
            if ok {
                return ((ns, ne), State::ReferenceLength(la, cycle));
            }
        }
    }
    ((ns, ne), State::Literal(ext_alt))
}

/// `ga4gh:VA.` identifier of the allele `alt` replacing `seq[start..end]`
/// on the sequence with refget accession `accession`.
pub fn allele_id(seq: &[u8], accession: &str, start: u64, end: u64, alt: &[u8]) -> String {
    let ((s, e), state) = normalize(seq, start, end, alt);
    let loc = format!(
        r#"{{"end":{e},"sequenceReference":{{"refgetAccession":"{accession}","type":"SequenceReference"}},"start":{s},"type":"SequenceLocation"}}"#
    );
    let state = match state {
        State::Literal(v) => format!(
            r#"{{"sequence":"{}","type":"LiteralSequenceExpression"}}"#,
            String::from_utf8_lossy(&v)
        ),
        State::ReferenceLength(l, r) => {
            format!(
                r#"{{"length":{l},"repeatSubunitLength":{r},"type":"ReferenceLengthExpression"}}"#
            )
        }
    };
    let allele = format!(
        r#"{{"location":"{}","state":{state},"type":"Allele"}}"#,
        sha512t24u(loc.as_bytes())
    );
    format!("ga4gh:VA.{}", sha512t24u(allele.as_bytes()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn digests_match_vrs_python_docstrings() {
        assert_eq!(sha512t24u(b""), "z4PhNX7vuL3xVChQ1m2AB9Yg5AULVxXc");
        assert_eq!(sha512t24u(b"ACGT"), "aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2");
        // ga4gh_digest(SequenceLocation) example of vrs-python 2.3.3.
        let loc = r#"{"end":44908822,"sequenceReference":{"refgetAccession":"SQ.F-LrLMe1SRpfUZHkQmvkVKFEGaoDeHul","type":"SequenceReference"},"start":44908821,"type":"SequenceLocation"}"#;
        assert_eq!(
            sha512t24u(loc.as_bytes()),
            "4t6JnYWqHwYw9WzBT_lmWBb3tLQNalkT"
        );
        assert_eq!(factors_desc(12), vec![12, 6, 4, 3, 2, 1]);
    }
}
