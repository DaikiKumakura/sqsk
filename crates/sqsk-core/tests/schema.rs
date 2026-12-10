//! Metadata written by every producer path validates against
//! spec/metadata.schema.json.

use sqsk_core::{BuildConfig, SetOp, SketchSet, SketchSpec};
use sqsk_format::{Limits, Reader, registry::Codec};
use sqsk_profile::{Profile, UPolicy};

fn metadata(bytes: &[u8]) -> serde_json::Value {
    Reader::open(std::io::Cursor::new(bytes), Limits::default())
        .unwrap()
        .metadata()
        .clone()
}

#[test]
fn produced_metadata_matches_schema() {
    let root = concat!(env!("CARGO_MANIFEST_DIR"), "/../../");
    let schema: serde_json::Value = serde_json::from_str(
        &std::fs::read_to_string(format!("{root}spec/metadata.schema.json")).unwrap(),
    )
    .unwrap();
    let validator = jsonschema::validator_for(&schema).unwrap();
    let fasta = format!("{root}tests/reference-parity/sourmash/input.fa");
    let cfg = |specs: &[&str], profile: Profile, hash, seed| BuildConfig {
        profile,
        sketches: specs
            .iter()
            .map(|s| SketchSpec::parse(s).unwrap())
            .collect(),
        hash,
        seed,
        record_file_name: true,
        alignment_filter: Default::default(),
        reference: None,
    };
    let dna = Profile::DnaKmer {
        k: 21,
        canonical: true,
        u_policy: UPolicy::ToT,
    };
    let all = [
        "ell",
        "hll",
        "ull",
        "hllpp",
        "theta",
        "fmh:10",
        "bottomk:100",
        "ss1:64",
        "ss2:64",
        "cms:3,64",
        "spacesaving:32",
        "exact",
    ];
    let a = SketchSet::build(
        &cfg(&all, dna.clone(), sqsk_hash::HashAlgorithm::Xxh3_64, 0),
        &fasta,
    )
    .unwrap();
    let mut merged = a.clone();
    merged
        .merge(
            &SketchSet::build(
                &cfg(&all, dna, sqsk_hash::HashAlgorithm::Xxh3_64, 0),
                &fasta,
            )
            .unwrap(),
        )
        .unwrap();
    merged.set_parents(vec!["0".repeat(64), "f".repeat(64)]);
    let (derived, _) = a.set_operation(&a, SetOp::Intersection).unwrap();
    let sig = std::fs::read(format!("{root}tests/reference-parity/sourmash/input.sig")).unwrap();
    let imported = sqsk_core::sourmash::from_signature_bytes(&sig, Some(21)).unwrap();
    let sm = SketchSet::build(
        &cfg(
            &["fmh-abund:100"],
            Profile::SourmashDna { k: 31 },
            sqsk_hash::HashAlgorithm::SourmashMurmur64,
            42,
        ),
        &fasta,
    )
    .unwrap();
    // ProbMinHash cannot be merged, so it is validated on its own build.
    let pmh = SketchSet::build(
        &cfg(
            &["pmh:16", "exact"],
            Profile::DnaKmer {
                k: 21,
                canonical: true,
                u_policy: UPolicy::ToT,
            },
            sqsk_hash::HashAlgorithm::Xxh3_64,
            0,
        ),
        &fasta,
    )
    .unwrap();
    for (name, set) in [
        ("build", &a),
        ("probminhash", &pmh),
        ("merge", &merged),
        ("intersect", &derived),
        ("import", &imported),
        ("sourmash", &sm),
    ] {
        for codec in [Codec::Uncompressed, Codec::Zstd] {
            let m = metadata(&set.to_bytes(codec).unwrap());
            let errors: Vec<String> = validator
                .iter_errors(&m)
                .map(|e| format!("{} at {}", e, e.instance_path))
                .collect();
            assert!(errors.is_empty(), "{name}: {errors:?}");
        }
    }
    // The schema rejects what the format forbids.
    let mut bad = metadata(&a.to_bytes(Codec::Uncompressed).unwrap());
    bad["statistics"]["exact"]["records"] = serde_json::json!(-1);
    assert!(!validator.is_valid(&bad));
    bad = metadata(&a.to_bytes(Codec::Uncompressed).unwrap());
    bad.as_object_mut().unwrap().remove("provenance");
    assert!(!validator.is_valid(&bad));
}
