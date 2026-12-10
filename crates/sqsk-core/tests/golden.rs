//! Golden containers (tests/golden/): files written by an earlier release must
//! stay readable, decode to the sketches the current code builds from the same
//! input, and verify. Regenerate only for a deliberate format change:
//! `SQSK_UPDATE_GOLDEN=1 cargo test -p sqsk-core --test golden`.

use sqsk_core::{BuildConfig, SketchSet, SketchSpec};
use sqsk_format::registry::Codec;
use sqsk_profile::{Profile, UPolicy};

struct Case {
    file: &'static str,
    specs: &'static [&'static str],
    profile: Profile,
    hash: sqsk_hash::HashAlgorithm,
    seed: u64,
    codec: Codec,
}

fn cases() -> Vec<Case> {
    let all: &'static [&'static str] = &[
        "ell",
        "hll",
        "ull",
        "hllpp",
        "theta",
        "fmh:10",
        "bottomk:100",
        "ss1:64",
        "ss2:64",
        "exact",
    ];
    let dna = Profile::DnaKmer {
        k: 21,
        canonical: true,
        u_policy: UPolicy::ToT,
    };
    vec![
        Case {
            file: "dna-k21-all.sqsk",
            specs: all,
            profile: dna.clone(),
            hash: sqsk_hash::HashAlgorithm::Xxh3_64,
            seed: 0,
            codec: Codec::Uncompressed,
        },
        Case {
            file: "dna-k21-all-zstd.sqsk",
            specs: all,
            profile: dna,
            hash: sqsk_hash::HashAlgorithm::Xxh3_64,
            seed: 7,
            codec: Codec::Zstd,
        },
        Case {
            file: "sourmash-k31.sqsk",
            specs: &["fmh-abund:100", "bottomk:500"],
            profile: Profile::SourmashDna { k: 31 },
            hash: sqsk_hash::HashAlgorithm::SourmashMurmur64,
            seed: 42,
            codec: Codec::Zstd,
        },
        // Added in 0.4.
        Case {
            file: "dna-k15-frequency.sqsk",
            specs: &["cms:3,64", "spacesaving:16", "pmh:32", "exact"],
            profile: Profile::DnaKmer {
                k: 15,
                canonical: true,
                u_policy: UPolicy::ToT,
            },
            hash: sqsk_hash::HashAlgorithm::Xxh3_64,
            seed: 0,
            codec: Codec::Zstd,
        },
    ]
}

#[test]
fn golden_containers_stay_readable_and_equal() {
    let root = concat!(env!("CARGO_MANIFEST_DIR"), "/../../");
    let input = format!("{root}tests/reference-parity/sourmash/input.fa");
    let update = std::env::var_os("SQSK_UPDATE_GOLDEN").is_some();
    for c in cases() {
        let cfg = BuildConfig {
            profile: c.profile,
            sketches: c
                .specs
                .iter()
                .map(|s| SketchSpec::parse(s).unwrap())
                .collect(),
            hash: c.hash,
            seed: c.seed,
            record_file_name: false,
            alignment_filter: Default::default(),
            reference: None,
        };
        let built = SketchSet::build(&cfg, &input).unwrap();
        let path = format!("{root}tests/golden/{}", c.file);
        if update {
            std::fs::write(&path, built.to_bytes(c.codec).unwrap()).unwrap();
        }
        let golden = std::fs::read(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
        let read = SketchSet::from_bytes(&golden).unwrap_or_else(|e| panic!("{}: {e}", c.file));
        assert_eq!(read.sketches(), built.sketches(), "{}", c.file);
        assert_eq!(read.stats(), built.stats(), "{}", c.file);
        assert_eq!(
            read.summary()["estimates"],
            built.summary()["estimates"],
            "{}",
            c.file
        );
    }
}
