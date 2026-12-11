//! Parity with bcftools 1.25 `norm -m-any` (with and without `-f`).

use sqsk_variant::{Allele, Kind, Reference, VariantReader, normalize, sniff};
use std::io::{BufReader, Read};

fn dir() -> String {
    concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/variant/"
    )
    .to_string()
}

fn reference() -> Reference {
    let f = std::fs::File::open(format!("{}ref.fa", dir())).unwrap();
    Reference::from_fasta(Box::new(BufReader::new(f))).unwrap()
}

/// Sequence alleles of a bcftools output VCF, in file order.
fn expected(name: &str) -> Vec<Allele> {
    std::fs::read_to_string(format!("{}{name}", dir()))
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .filter_map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[4] != "*" && f[4] != ".").then(|| Allele {
                contig: f[0].into(),
                pos: f[1].parse().unwrap(),
                reference: f[3].as_bytes().to_vec(),
                alternate: f[4].as_bytes().to_vec(),
                alt_index: 0,
            })
        })
        .collect()
}

fn bytes(kind: Kind) -> Vec<u8> {
    let raw = std::fs::read(format!(
        "{}input.{}",
        dir(),
        if kind == Kind::Vcf { "vcf" } else { "bcf" }
    ))
    .unwrap();
    if kind == Kind::Vcf {
        return raw;
    }
    let mut out = Vec::new();
    flate2::read::MultiGzDecoder::new(&raw[..])
        .read_to_end(&mut out)
        .unwrap();
    out
}

fn read(kind: Kind, reference: Option<&Reference>) -> Vec<Allele> {
    let b = bytes(kind);
    assert_eq!(sniff(&b), Some(kind));
    let mut r = VariantReader::new(kind, Box::new(std::io::Cursor::new(b))).unwrap();
    let mut out = Vec::new();
    while let Some(a) = r.next_allele(reference).unwrap() {
        out.push(a);
    }
    assert!(r.stats().skipped > 0);
    out
}

type Key = (String, u64, Vec<u8>, Vec<u8>);

/// Alleles as sorted (contig, pos, REF, ALT) tuples.
fn sorted(v: Vec<Allele>) -> Vec<Key> {
    let mut k: Vec<Key> = v
        .into_iter()
        .map(|a| (a.contig, a.pos, a.reference, a.alternate))
        .collect();
    k.sort();
    k
}

#[test]
fn left_aligned_alleles_equal_bcftools_norm_with_reference() {
    let r = reference();
    let want = sorted(expected("expected_norm_ref.vcf"));
    for kind in [Kind::Vcf, Kind::Bcf] {
        assert_eq!(sorted(read(kind, Some(&r))), want, "{kind:?}");
    }
    // The fixture exercises left shifts (positions that move).
    let split = expected("expected_norm_noref.vcf");
    let moved = split
        .iter()
        .zip(&expected("expected_norm_ref.vcf"))
        .filter(|(a, b)| a.pos != b.pos)
        .count();
    assert!(moved > 5, "{moved}");
}

#[test]
fn trim_only_is_bcftools_split_trimmed_and_left_aligns_to_the_reference_result() {
    let r = reference();
    let split = expected("expected_norm_noref.vcf");
    for kind in [Kind::Vcf, Kind::Bcf] {
        let got = read(kind, None);
        assert_eq!(got.len(), split.len());
        let mut trimmed = 0;
        for (g, s) in got.iter().zip(&split) {
            // Same allele as the bcftools split, only trimmed: a suffix and
            // a prefix of equal length removed from both REF and ALT.
            let lead = (g.pos - s.pos) as usize;
            let tail_r = s.reference.len() - lead - g.reference.len();
            let tail_a = s.alternate.len() - lead - g.alternate.len();
            assert_eq!(tail_r, tail_a, "{s:?} -> {g:?}");
            assert_eq!(
                &s.reference[lead..lead + g.reference.len()],
                &g.reference[..]
            );
            assert_eq!(
                &s.alternate[lead..lead + g.alternate.len()],
                &g.alternate[..]
            );
            assert!(
                g.reference.len() == 1
                    || g.alternate.len() == 1
                    || g.reference[0] != g.alternate[0]
            );
            assert!(
                g.reference.last() != g.alternate.last()
                    || g.reference.len() == 1
                    || g.alternate.len() == 1
            );
            trimmed += usize::from(
                (g.pos, &g.reference, &g.alternate) != (s.pos, &s.reference, &s.alternate),
            );
        }
        assert!(trimmed > 5);
        // Left-aligning the trim-only alleles gives the reference result.
        let seq = r.sequence("chr1").unwrap();
        let realigned: Vec<Allele> = got
            .iter()
            .map(|a| {
                let (pos, reference, alternate) =
                    normalize(a.pos, &a.reference, &a.alternate, Some(seq)).unwrap();
                Allele {
                    contig: a.contig.clone(),
                    pos,
                    reference,
                    alternate,
                    alt_index: a.alt_index,
                }
            })
            .collect();
        assert_eq!(sorted(realigned), sorted(expected("expected_norm_ref.vcf")));
    }
}

#[test]
fn ref_mismatch_and_unknown_contig_are_errors() {
    let r = reference();
    let seq = r.sequence("chr1").unwrap();
    let wrong = if seq[9] == b'A' { b"C" } else { b"A" };
    let e = normalize(10, wrong, b"G", Some(seq)).unwrap_err();
    assert!(e.0.contains("does not match"), "{e}");
    let vcf = b"##fileformat=VCFv4.3\n##contig=<ID=chrX>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchrX\t5\t.\tA\tG\t.\t.\t.\n".to_vec();
    let mut rd = VariantReader::new(Kind::Vcf, Box::new(std::io::Cursor::new(vcf))).unwrap();
    let e = rd.next_allele(Some(&r)).unwrap_err();
    assert!(e.0.contains("not in the reference"), "{e}");
}

#[test]
fn symbolic_and_breakend_alleles_are_skipped() {
    let vcf = b"##fileformat=VCFv4.3\n##contig=<ID=chr1>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
chr1\t5\t.\tA\t<DEL>,G[chr1:20[,.A,A.,*\t.\t.\t.\nchr1\t9\t.\tA\tAC\t.\t.\t.\n".to_vec();
    let mut rd = VariantReader::new(Kind::Vcf, Box::new(std::io::Cursor::new(vcf))).unwrap();
    let a = rd.next_allele(None).unwrap().unwrap();
    assert_eq!(
        (a.pos, &a.reference[..], &a.alternate[..]),
        (9, &b"A"[..], &b"AC"[..])
    );
    assert!(rd.next_allele(None).unwrap().is_none());
    assert_eq!(rd.stats().skipped, 5);
}

#[test]
fn reference_digest_ignores_wrapping_case_and_description() {
    let a = Reference::from_fasta(Box::new(std::io::Cursor::new(
        b">c one\nACGT\nac\n".to_vec(),
    )))
    .unwrap();
    let b =
        Reference::from_fasta(Box::new(std::io::Cursor::new(b">c\nACGTAC\n".to_vec()))).unwrap();
    let c =
        Reference::from_fasta(Box::new(std::io::Cursor::new(b">c\nACGTAA\n".to_vec()))).unwrap();
    assert_eq!(a.digest(), b.digest());
    assert_ne!(a.digest(), c.digest());
}

proptest::proptest! {
    /// Corrupted VCF or BCF yields errors, never panics.
    #[test]
    fn corrupted_input_never_panics(
        edits in proptest::collection::vec((0usize..20_000, proptest::prelude::any::<u8>()), 1..16),
        cut in 0usize..40_000,
        bcf in proptest::prelude::any::<bool>(),
        with_ref in proptest::prelude::any::<bool>(),
    ) {
        let kind = if bcf { Kind::Bcf } else { Kind::Vcf };
        let mut b = bytes(kind);
        for (i, v) in edits {
            let n = b.len();
            b[i % n] = v;
        }
        b.truncate(cut.max(4));
        let r = reference();
        if let Ok(mut rd) = VariantReader::new(kind, Box::new(std::io::Cursor::new(b))) {
            for _ in 0..10_000 {
                match rd.next_allele(with_ref.then_some(&r)) {
                    Ok(Some(_)) => {}
                    _ => break,
                }
            }
        }
    }
}

/// bcftools GT of a split record in the canonical text (unphased sorted).
fn canonical_bcftools(gt: &str) -> String {
    let phased = gt.contains('|');
    let alleles: Vec<Option<usize>> = gt.split(['/', '|']).map(|a| a.parse().ok()).collect();
    sqsk_variant::genotype_text(&alleles, phased, 1)
}

#[test]
fn genotypes_equal_bcftools_split_with_other_alt_as_reference() {
    let r = reference();
    let text = std::fs::read_to_string(format!("{}expected_norm_ref.vcf", dir())).unwrap();
    let mut want: Vec<String> = Vec::new();
    for l in text.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = l.split('\t').collect();
        if f[4] == "*" || f[4] == "." {
            continue;
        }
        for (s, gt) in ["s1", "s2", "s3"].iter().zip(&f[9..]) {
            want.push(format!(
                "{}:{}:{}>{}:{s}:{}",
                f[0],
                f[1],
                f[3],
                f[4],
                canonical_bcftools(gt)
            ));
        }
    }
    want.sort();
    for kind in [Kind::Vcf, Kind::Bcf] {
        let mut rd = VariantReader::new(kind, Box::new(std::io::Cursor::new(bytes(kind)))).unwrap();
        let mut got = Vec::new();
        let mut other = 0;
        while let Some(a) = rd.next_allele(Some(&r)).unwrap() {
            for (s, gt) in rd.genotypes(&a).unwrap() {
                other += usize::from(gt.contains('o'));
                // bcftools writes another ALT as 0.
                let as_bcftools = gt.replace('o', "0");
                let alleles: Vec<Option<usize>> = as_bcftools
                    .split(['/', '|'])
                    .map(|x| x.parse().ok())
                    .collect();
                let canon = sqsk_variant::genotype_text(&alleles, gt.contains('|'), 1);
                got.push(format!(
                    "{}:{}:{}>{}:{s}:{canon}",
                    a.contig,
                    a.pos,
                    String::from_utf8_lossy(&a.reference),
                    String::from_utf8_lossy(&a.alternate)
                ));
            }
        }
        got.sort();
        assert_eq!(got, want, "{kind:?}");
        assert!(other > 0, "fixture has genotypes with another ALT");
    }
}

#[test]
fn genotype_text_rules() {
    use sqsk_variant::genotype_text as t;
    assert_eq!(t(&[Some(2), Some(1)], false, 1), "1/o");
    assert_eq!(t(&[Some(2), Some(1)], true, 1), "o|1");
    assert_eq!(t(&[None, Some(0)], false, 2), "0/.");
    assert_eq!(t(&[Some(1)], false, 1), "1");
    assert_eq!(
        t(&[Some(1), Some(0)], false, 1),
        t(&[Some(0), Some(1)], false, 1)
    );
    assert_ne!(
        t(&[Some(1), Some(0)], true, 1),
        t(&[Some(0), Some(1)], true, 1)
    );
}

#[test]
fn vrs_identifiers_equal_vrs_python() {
    let dir = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/variant/"
    );
    let f = std::fs::File::open(format!("{dir}ref.fa")).unwrap();
    let r = sqsk_variant::Reference::from_fasta(Box::new(std::io::BufReader::new(f))).unwrap();
    let tsv = std::fs::read_to_string(format!("{dir}expected_vrs.tsv")).unwrap();
    let mut n = 0;
    let mut rle = 0;
    for line in tsv.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let seq = r.sequence(f[0]).unwrap();
        let pos: u64 = f[1].parse().unwrap();
        let acc = sqsk_variant::vrs::refget_accession(seq);
        let (s, e) = (pos - 1, pos - 1 + f[2].len() as u64);
        let id = sqsk_variant::vrs::allele_id(seq, &acc, s, e, f[3].as_bytes());
        assert_eq!(id, f[4], "{line}");
        if matches!(
            sqsk_variant::vrs::normalize(seq, s, e, f[3].as_bytes()).1,
            sqsk_variant::vrs::State::ReferenceLength(..)
        ) {
            rle += 1;
        }
        n += 1;
    }
    assert!(n > 100);
    assert!(
        rle > 0,
        "fixture must exercise reference length expressions"
    );
}
