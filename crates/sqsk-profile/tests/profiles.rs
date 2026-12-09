//! Profile semantics tests.

use proptest::prelude::*;
use sqsk_fastx::Record;
use sqsk_profile::*;

fn rec(id: &str, seq: &str) -> Record {
    Record {
        header: id.as_bytes().to_vec(),
        seq: seq.as_bytes().to_vec(),
        qual: None,
    }
}

fn elements(p: &Profile, r: &Record) -> (Vec<Vec<u8>>, ExtractionStats) {
    let mut out = Vec::new();
    let mut st = ExtractionStats::default();
    let mut buf = Vec::new();
    p.extract(r, &mut st, &mut buf, &mut |e| out.push(e.to_vec()))
        .unwrap();
    (out, st)
}

fn revcomp(s: &str) -> String {
    s.chars()
        .rev()
        .map(|c| match c {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            'T' => 'A',
            x => x,
        })
        .collect()
}

#[test]
fn canonical_kmers() {
    let p = Profile::DnaKmer {
        k: 3,
        canonical: true,
        u_policy: UPolicy::ToT,
    };
    let (e, st) = elements(&p, &rec("r", "acgTTT"));
    let got: Vec<String> = e
        .iter()
        .map(|x| String::from_utf8(x.clone()).unwrap())
        .collect();
    // ACG (rc CGT) -> ACG; CGT (rc ACG) -> ACG; GTT (rc AAC) -> AAC; TTT (rc AAA) -> AAA
    assert_eq!(got, ["ACG", "ACG", "AAC", "AAA"]);
    assert_eq!(st.elements, 4);
    assert_eq!(st.filtered, 0);
}

#[test]
fn ambiguous_bases_filtered_and_counted() {
    let p = Profile::DnaKmer {
        k: 3,
        canonical: false,
        u_policy: UPolicy::Reject,
    };
    let (e, st) = elements(&p, &rec("r", "ACGNACGU"));
    assert_eq!(e, [b"ACG".to_vec(), b"ACG".to_vec()]);
    assert_eq!(st.filtered, 4); // 6 windows, 2 valid
    let p = Profile::DnaKmer {
        k: 3,
        canonical: false,
        u_policy: UPolicy::ToT,
    };
    let (e, _) = elements(&p, &rec("r", "ACGU"));
    assert_eq!(e, [b"ACG".to_vec(), b"CGT".to_vec()]);
}

#[test]
fn read_sequence_and_id() {
    let p = Profile::ReadSequence {
        u_policy: UPolicy::ToT,
    };
    let (e, _) = elements(&p, &rec("r", "acgun"));
    assert_eq!(e, [b"ACGTN".to_vec()]);
    let mut st = ExtractionStats::default();
    assert!(
        p.extract(&rec("r", "AC-G"), &mut st, &mut Vec::new(), &mut |_| {})
            .is_err()
    );
    let p = Profile::ReadId {
        namespace: "SRR1".into(),
        split_mate_suffix: true,
    };
    let (e1, _) = elements(&p, &rec("read7/1 extra", "A"));
    let (e2, _) = elements(&p, &rec("read7/2", "A"));
    assert_eq!(e1, [b"SRR1\0read7\x001".to_vec()]);
    assert_ne!(e1, e2);
}

#[test]
fn descriptors_complete_and_domains_distinct() {
    let ps = [
        Profile::DnaKmer {
            k: 21,
            canonical: true,
            u_policy: UPolicy::ToT,
        },
        Profile::DnaKmer {
            k: 31,
            canonical: true,
            u_policy: UPolicy::ToT,
        },
        Profile::DnaKmer {
            k: 31,
            canonical: false,
            u_policy: UPolicy::ToT,
        },
        Profile::ReadSequence {
            u_policy: UPolicy::ToT,
        },
        Profile::ReadId {
            namespace: String::new(),
            split_mate_suffix: true,
        },
    ];
    let required = [
        "profile_id",
        "profile_version",
        "input_format_constraints",
        "element_definition",
        "canonical_encoding",
        "normalization_rules",
        "reference_requirements",
        "namespace_requirements",
        "filtering_rules",
        "strand_semantics",
        "multiplicity_semantics",
        "partition_semantics",
        "hash_domain",
        "compatibility_rules",
    ];
    let mut domains = std::collections::HashSet::new();
    for p in &ps {
        let d = p.descriptor();
        for f in required {
            assert!(d.get(f).is_some(), "{} missing {f}", p.id());
        }
        assert!(domains.insert(p.hash_domain()));
    }
    assert!(
        Profile::DnaKmer {
            k: 0,
            canonical: true,
            u_policy: UPolicy::ToT
        }
        .validate()
        .is_err()
    );
}

proptest! {
    #[test]
    fn canonical_is_strand_invariant(seq in "[ACGT]{1,60}", k in 1usize..12) {
        let p = Profile::DnaKmer { k, canonical: true, u_policy: UPolicy::ToT };
        let (mut a, sa) = elements(&p, &rec("x", &seq));
        let (mut b, sb) = elements(&p, &rec("x", &revcomp(&seq)));
        a.sort();
        b.sort();
        prop_assert_eq!(a, b);
        prop_assert_eq!(sa.elements, sb.elements);
    }

    #[test]
    fn filtered_plus_emitted_equals_windows(seq in "[ACGTNacgtn-]{0,80}", k in 1usize..10) {
        let p = Profile::DnaKmer { k, canonical: true, u_policy: UPolicy::ToT };
        let (_, st) = elements(&p, &rec("x", &seq));
        let windows = if seq.len() >= k { (seq.len() - k + 1) as u64 } else { 0 };
        prop_assert_eq!(st.elements + st.filtered, windows);
    }
}
