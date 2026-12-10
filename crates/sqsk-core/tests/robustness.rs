//! Robustness of the readers against corrupted input (property tests; the
//! coverage-guided fuzz targets in `fuzz/` run the same properties in CI).
//!
//! Properties: decoding never panics, and whatever decodes re-encodes to a
//! payload that decodes to the same sketch.

use proptest::prelude::*;
use sqsk_core::{AnySketch, BuildConfig, SketchSet, SketchSpec};
use sqsk_format::registry::Codec;
use sqsk_profile::{Profile, UPolicy};
use std::sync::OnceLock;

/// Valid payloads (block type, bytes) and a valid container.
type Valid = (Vec<(u16, Vec<u8>)>, Vec<u8>);

fn valid() -> &'static Valid {
    static V: OnceLock<Valid> = OnceLock::new();
    V.get_or_init(|| {
        let specs = [
            "ell:2,20,8",
            "hll:6",
            "ull:6",
            "hllpp:10,12",
            "theta:5",
            "fmh:4",
            "fmh-abund:4",
            "bottomk:20",
            "bottomk-abund:20",
            "ss1:16",
            "ss2:16",
            "cms:2,8",
            "spacesaving:4",
            "pmh:4",
            "exact:100000",
        ];
        let cfg = BuildConfig {
            profile: Profile::DnaKmer {
                k: 11,
                canonical: true,
                u_policy: UPolicy::ToT,
            },
            sketches: specs
                .iter()
                .map(|s| SketchSpec::parse(s).unwrap())
                .collect(),
            hash: sqsk_hash::HashAlgorithm::Xxh3_64,
            seed: 0,
            record_file_name: false,
            alignment_filter: Default::default(),
            reference: None,
        };
        let mut g = sqsk_hash::SplitMix64::new(5);
        let seq: String = (0..400)
            .map(|_| b"ACGT"[(g.next() % 4) as usize] as char)
            .collect();
        let dir = std::env::temp_dir().join("sqsk-core-robustness");
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("in.fa");
        std::fs::write(&p, format!(">r\n{seq}\n")).unwrap();
        let set = SketchSet::build(&cfg, &p.to_string_lossy()).unwrap();
        let payloads = set
            .sketches()
            .iter()
            .map(|s| (s.block_type(), s.encode()))
            .collect();
        (payloads, set.to_bytes(Codec::Uncompressed).unwrap())
    })
}

fn mutate(mut b: Vec<u8>, edits: &[(usize, u8)], truncate: Option<usize>, extra: &[u8]) -> Vec<u8> {
    for &(i, x) in edits {
        if !b.is_empty() {
            let n = b.len();
            b[i % n] ^= x;
        }
    }
    if let Some(t) = truncate {
        b.truncate(t % (b.len() + 1));
    }
    b.extend_from_slice(extra);
    b
}

fn check_payload(block_type: u16, data: &[u8]) {
    if let Ok(Some(s)) = AnySketch::decode(block_type, data) {
        let _ = s.estimate();
        let again = AnySketch::decode(block_type, &s.encode()).expect("re-encoded payload decodes");
        assert_eq!(
            again.as_ref(),
            Some(&s),
            "re-encoding is not stable for block {block_type:#06x}"
        );
    }
}

/// Inputs found by coverage-guided fuzzing (fuzz/), kept as regressions.
#[test]
fn fuzz_regressions() {
    // ExaLogLog with p + t overflowing u8 in an error message.
    let crash = [1u8, 1, 1, 0, 255, 255, 255, 247, 0, 247];
    check_payload(u16::from_le_bytes([crash[0], crash[1]]), &crash[2..]);
}

proptest! {
    #![proptest_config(ProptestConfig { cases: std::env::var("SQSK_PROPTEST_CASES").ok().and_then(|v| v.parse().ok()).unwrap_or(2000), ..ProptestConfig::default() })]

    #[test]
    fn mutated_payloads_never_panic(
        which in 0usize..12,
        edits in prop::collection::vec((any::<usize>(), 1u8..=255), 0..6),
        truncate in prop::option::of(any::<usize>()),
        extra in prop::collection::vec(any::<u8>(), 0..4),
    ) {
        let (t, p) = &valid().0[which];
        check_payload(*t, &mutate(p.clone(), &edits, truncate, &extra));
    }

    #[test]
    fn random_payloads_never_panic(t in 0u16..0x0600, data in prop::collection::vec(any::<u8>(), 0..200)) {
        check_payload(t, &data);
    }

    #[test]
    fn mutated_containers_never_panic(
        edits in prop::collection::vec((any::<usize>(), 1u8..=255), 0..4),
        truncate in prop::option::of(any::<usize>()),
    ) {
        let data = mutate(valid().1.clone(), &edits, truncate, &[]);
        if let Ok(s) = SketchSet::from_bytes(&data) {
            let back = SketchSet::from_bytes(&s.to_bytes(Codec::Uncompressed).unwrap()).unwrap();
            prop_assert_eq!(back.sketches(), s.sketches());
        }
    }
}
