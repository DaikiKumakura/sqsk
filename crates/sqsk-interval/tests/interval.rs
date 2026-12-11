//! Interval reader and exact union against bedtools 2.31.1 (ADR-0025).

use proptest::prelude::*;
use sqsk_interval::{Format, Interval, IntervalReader, IntervalUnion};
use std::collections::BTreeSet;

const DIR: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/reference-parity/interval/"
);

fn read(name: &str) -> (IntervalUnion, Format, u64) {
    let f = std::fs::File::open(format!("{DIR}{name}")).unwrap();
    let mut r = IntervalReader::new(std::io::BufReader::new(f));
    let mut u = IntervalUnion::new();
    let mut iv = Interval::default();
    while r.next_interval(&mut iv).unwrap() {
        u.add(&iv.contig, iv.start, iv.end);
    }
    (u, r.format().unwrap(), r.stats().records)
}

/// bedtools merge output as canonical parts (contigs in byte order).
fn expected(name: &str) -> IntervalUnion {
    let text = std::fs::read_to_string(format!("{DIR}{name}")).unwrap();
    let mut parts: std::collections::BTreeMap<Vec<u8>, Vec<(u64, u64)>> = Default::default();
    for l in text.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        parts
            .entry(f[0].as_bytes().to_vec())
            .or_default()
            .push((f[1].parse().unwrap(), f[2].parse().unwrap()));
    }
    // from_parts also checks that bedtools' output is canonical.
    IntervalUnion::from_parts(parts.into_iter().collect()).unwrap()
}

#[test]
fn union_matches_bedtools_merge_for_bed_gff3_and_gtf() {
    let want = expected("expected_merged_a.bed");
    for (name, fmt) in [
        ("a.bed", Format::Bed),
        ("a.gff3", Format::Gff3),
        ("a.gtf", Format::Gtf),
    ] {
        let (u, f, records) = read(name);
        assert_eq!(f, fmt, "{name}");
        assert!(records > 400, "{name}");
        assert_eq!(u, want, "{name}");
    }
    assert_eq!(expected("expected_merged_a_gff3.bed"), want);
    assert_eq!(expected("expected_merged_a_gtf.bed"), want);
    assert!(want.covered_bases() > 0 && want.contig_count() == 4);
}

#[test]
fn set_operations_match_bedtools() {
    let (a, _, _) = read("a.bed");
    let (b, _, _) = read("b.bed");
    assert_eq!(b, expected("expected_merged_b.bed"));
    let mut u = a.clone();
    u.merge(&b);
    assert_eq!(u, expected("expected_union_ab.bed"));
    assert_eq!(a.intersection(&b), expected("expected_intersect_ab.bed"));
    assert_eq!(a.difference(&b), expected("expected_subtract_ab.bed"));
    assert!(a.intersection(&b).covered_bases() > 0);
}

#[test]
fn distinct_records_match_sort_unique() {
    let f = std::fs::File::open(format!("{DIR}a.gtf")).unwrap();
    let mut r = IntervalReader::new(std::io::BufReader::new(f));
    let mut iv = Interval::default();
    let mut seen = BTreeSet::new();
    let mut buf = Vec::new();
    while r.next_interval(&mut iv).unwrap() {
        iv.encode(&mut buf);
        seen.insert(buf.clone());
    }
    let want: usize = std::fs::read_to_string(format!("{DIR}expected_distinct_a.txt"))
        .unwrap()
        .trim()
        .parse()
        .unwrap();
    assert_eq!(seen.len(), want);
}

fn parse(text: &str) -> Result<Vec<Interval>, String> {
    let mut r = IntervalReader::new(text.as_bytes());
    let mut v = Vec::new();
    let mut iv = Interval::default();
    while r.next_interval(&mut iv).map_err(|e| e.0)? {
        v.push(iv.clone());
    }
    Ok(v)
}

#[test]
fn reader_rules() {
    // Zero-length BED rows are records that cover nothing.
    let mut r = IntervalReader::new(&b"browser x\nc\t5\t5\nc\t1\t3\r\n\n"[..]);
    let mut iv = Interval::default();
    let mut u = IntervalUnion::new();
    while r.next_interval(&mut iv).unwrap() {
        u.add(&iv.contig, iv.start, iv.end);
    }
    assert_eq!((r.stats().records, r.stats().empty), (2, 1));
    assert_eq!(u.covered_bases(), 2);
    // GFF3 FASTA section ends the features.
    let v = parse("##gff-version 3\nc\ts\tt\t1\t1\t.\t+\t.\tID=x\n##FASTA\n>c\nACGT\n").unwrap();
    assert_eq!((v.len(), v[0].start, v[0].end), (1, 0, 1));
    for bad in [
        "c\t5\t4\n",
        "c\t-1\t4\n",
        "c 1 4\n",
        "c\t1\n",
        "\t1\t4\n",
        "c\ts\tt\t0\t3\t.\t+\t.\tID=x\n",
        "c\ts\tt\t4\t3\t.\t+\t.\tID=x\n",
        "c\t1\t4\nc\tx\t5\n",
        "##gff-version 3\nc\t1\t4\n",
    ] {
        assert!(parse(bad).is_err(), "{bad:?}");
    }
}

#[test]
fn from_parts_rejects_non_canonical() {
    for parts in [
        vec![(b"c".to_vec(), vec![(1, 1)])],
        vec![(b"c".to_vec(), vec![(1, 3), (3, 5)])],
        vec![(b"c".to_vec(), vec![(4, 6), (1, 2)])],
        vec![(b"d".to_vec(), vec![(1, 2)]), (b"c".to_vec(), vec![(1, 2)])],
        vec![(b"c".to_vec(), vec![])],
        vec![(vec![], vec![(1, 2)])],
    ] {
        assert!(IntervalUnion::from_parts(parts).is_err());
    }
}

fn brute(v: &[(u8, u64, u64)]) -> BTreeSet<(u8, u64)> {
    v.iter()
        .flat_map(|&(c, s, e)| (s..e).map(move |p| (c, p)))
        .collect()
}

fn of(v: &[(u8, u64, u64)]) -> IntervalUnion {
    let mut u = IntervalUnion::new();
    for &(c, s, e) in v {
        u.add(&[b'a' + c], s, e);
    }
    u
}

proptest! {
    #[test]
    fn exact_against_enumeration(
        a in prop::collection::vec((0u8..3, 0u64..200, 0u64..40), 0..60),
        b in prop::collection::vec((0u8..3, 0u64..200, 0u64..40), 0..60),
    ) {
        let a: Vec<_> = a.into_iter().map(|(c, s, l)| (c, s, s + l)).collect();
        let b: Vec<_> = b.into_iter().map(|(c, s, l)| (c, s, s + l)).collect();
        let (ua, ub) = (of(&a), of(&b));
        let (sa, sb) = (brute(&a), brute(&b));
        prop_assert_eq!(ua.covered_bases(), sa.len() as u64);
        prop_assert_eq!(ua.intersection(&ub).covered_bases(), sa.intersection(&sb).count() as u64);
        prop_assert_eq!(ua.difference(&ub).covered_bases(), sa.difference(&sb).count() as u64);
        let mut u = ua.clone();
        u.merge(&ub);
        prop_assert_eq!(u.covered_bases(), sa.union(&sb).count() as u64);
        // Canonical parts round-trip and results are canonical.
        for x in [&u, &ua.intersection(&ub), &ua.difference(&ub)] {
            prop_assert_eq!(&IntervalUnion::from_parts(x.contigs()).unwrap(), x);
        }
    }
}

#[test]
fn feature_ids_match_gffutils() {
    for (file, ftype, want) in [
        ("genes.gff3", "gene", "gff3_gene"),
        ("genes.gff3", "mRNA", "gff3_mrna"),
        ("genes.gff3", "CDS", "gff3_cds"),
        ("genes.gtf", "gene", "gtf_gene"),
        ("genes.gtf", "transcript", "gtf_transcript"),
    ] {
        let f = std::fs::File::open(format!("{DIR}{file}")).unwrap();
        let mut r = IntervalReader::new(std::io::BufReader::new(f));
        let mut iv = Interval::default();
        let mut got = BTreeSet::new();
        while r.next_interval(&mut iv).unwrap() {
            if iv.feature_type == ftype.as_bytes()
                && let Some(id) =
                    sqsk_interval::feature_id(r.format().unwrap(), &iv.feature_type, &iv.attributes)
            {
                got.insert(String::from_utf8(id).unwrap());
            }
        }
        let text = std::fs::read_to_string(format!("{DIR}expected_ids_{want}.txt")).unwrap();
        let expected: BTreeSet<String> = text.lines().map(String::from).collect();
        assert!(!expected.is_empty());
        assert_eq!(got, expected, "{file} {ftype}");
    }
    // GTF attribute forms: unquoted value, spacing, prefix-only keys.
    let id = |a: &str| sqsk_interval::feature_id(Format::Gtf, b"gene", a.as_bytes());
    assert_eq!(id(r#"gene_idx "a"; gene_id "g1";"#), Some(b"g1".to_vec()));
    assert_eq!(id("  gene_id g2 ;"), Some(b"g2".to_vec()));
    assert_eq!(id(r#"gene_id "";"#), None);
    let id3 = |a: &str| sqsk_interval::feature_id(Format::Gff3, b"gene", a.as_bytes());
    assert_eq!(id3("Name=x;ID=g%3B1"), Some(b"g%3B1".to_vec()));
    assert_eq!(id3("Name=x;IDs=y"), None);
}
