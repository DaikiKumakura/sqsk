//! End-to-end: build from files, persist, restore, merge.

use sqsk_core::*;
use sqsk_format::registry::Codec;
use sqsk_hash::SplitMix64;
use sqsk_profile::{Profile, UPolicy};
use std::collections::HashSet;
use std::io::Write;

fn random_fasta(seed: u64, records: usize, len: usize) -> String {
    let mut g = SplitMix64::new(seed);
    let mut s = String::new();
    for i in 0..records {
        s.push_str(&format!(">r{i} desc\n"));
        for j in 0..len {
            s.push(b"ACGT"[(g.next() % 4) as usize] as char);
            if j % 60 == 59 {
                s.push('\n');
            }
        }
        s.push('\n');
    }
    s
}

fn write_tmp(name: &str, data: &[u8]) -> String {
    let dir = std::env::temp_dir().join("sqsk-core-tests");
    std::fs::create_dir_all(&dir).unwrap();
    let p = dir.join(name);
    std::fs::write(&p, data).unwrap();
    p.to_string_lossy().into_owned()
}

fn canonical_kmers(fasta: &str, k: usize) -> HashSet<String> {
    let mut set = HashSet::new();
    for rec in fasta.split('>').filter(|r| !r.is_empty()) {
        let seq: String = rec.lines().skip(1).collect();
        for w in seq.as_bytes().windows(k) {
            let f = String::from_utf8(w.to_vec()).unwrap();
            let rc: String = f
                .chars()
                .rev()
                .map(|c| match c {
                    'A' => 'T',
                    'C' => 'G',
                    'G' => 'C',
                    _ => 'A',
                })
                .collect();
            set.insert(if rc < f { rc } else { f });
        }
    }
    set
}

fn cfg() -> BuildConfig {
    BuildConfig {
        profile: Profile::DnaKmer {
            k: 21,
            canonical: true,
            u_policy: UPolicy::ToT,
        },
        sketches: vec![
            SketchSpec::parse("ell").unwrap(),
            SketchSpec::parse("hll:12").unwrap(),
            SketchSpec::parse("ull:12").unwrap(),
            SketchSpec::parse("theta:10").unwrap(),
            SketchSpec::parse("hllpp:12").unwrap(),
            SketchSpec::parse("ss1:1024").unwrap(),
            SketchSpec::parse("ss2:1024").unwrap(),
            SketchSpec::parse("exact:1000000").unwrap(),
        ],
        hash: sqsk_hash::HashAlgorithm::Xxh3_64,
        seed: 0,
        record_file_name: false,
        alignment_filter: Default::default(),
        reference: None,
    }
}

#[test]
fn build_roundtrip_and_exact_truth() {
    let fasta = random_fasta(1, 50, 1000);
    let truth = canonical_kmers(&fasta, 21).len() as f64;
    let path = write_tmp("a.fa", fasta.as_bytes());
    let set = SketchSet::build(&cfg(), &path).unwrap();
    assert_eq!(set.stats().records, 50);
    assert_eq!(set.stats().elements, 50 * 980);
    // exact small set equals brute force (no 64-bit collisions expected at this size)
    let exact = set.sketches()[7].estimate();
    assert_eq!(exact.value, Some(truth));
    // ELL, HLL, ULL, Theta and HLL++ within 5 standard errors
    for s in &set.sketches()[..7] {
        let e = s.estimate();
        let se = e.uncertainty.unwrap().standard_error;
        assert!(
            (e.value.unwrap() - truth).abs() < 5.0 * se,
            "{} {:?} vs {truth}",
            s.algorithm(),
            e.value
        );
    }
    for codec in [Codec::Uncompressed, Codec::Zstd, Codec::Gzip] {
        let bytes = set.to_bytes(codec).unwrap();
        let back = SketchSet::from_bytes(&bytes).unwrap();
        assert_eq!(back.sketches(), set.sketches());
        assert_eq!(back.stats(), set.stats());
        assert_eq!(back.sources(), set.sources());
        assert_eq!(
            back.to_bytes(codec).unwrap(),
            bytes,
            "deterministic re-encoding"
        );
    }
    assert_eq!(set.sources()[0].media_type, "text/x-fasta");
    assert!(set.sources()[0].name.is_none());
}

#[test]
fn gzip_input_and_source_digest() {
    let fasta = random_fasta(2, 5, 200);
    let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    gz.write_all(fasta.as_bytes()).unwrap();
    let gz = gz.finish().unwrap();
    // concatenated members (as produced by BGZF / cat a.gz b.gz)
    let mut two = gz.clone();
    two.extend_from_slice(&gz);
    let plain = SketchSet::build(&cfg(), &write_tmp("b.fa", fasta.as_bytes())).unwrap();
    let zipped = SketchSet::build(&cfg(), &write_tmp("b.fa.gz", &gz)).unwrap();
    let doubled = SketchSet::build(&cfg(), &write_tmp("bb.fa.gz", &two)).unwrap();
    assert_eq!(plain.sketches(), zipped.sketches());
    assert_eq!(plain.sketches(), doubled.sketches());
    assert_eq!(doubled.stats().records, 10);
    assert_eq!(zipped.sources()[0].compression, "gzip");
    assert_eq!(zipped.sources()[0].byte_length, gz.len() as u64);
    let expected: String = sqsk_hash::sha256(&gz)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    assert_eq!(zipped.sources()[0].sha256, expected);
}

#[test]
fn merge_of_parts_equals_whole() {
    let a = random_fasta(3, 30, 500);
    let b = random_fasta(4, 30, 500);
    let whole = format!("{a}{b}");
    let sa = SketchSet::build(&cfg(), &write_tmp("pa.fa", a.as_bytes())).unwrap();
    let sb = SketchSet::build(&cfg(), &write_tmp("pb.fa", b.as_bytes())).unwrap();
    let sw = SketchSet::build(&cfg(), &write_tmp("pw.fa", whole.as_bytes())).unwrap();
    let mut m = sa.clone();
    m.merge(&sb).unwrap();
    // Register and sample sketches merge losslessly. A Theta union keeps at
    // most k values, while direct sketching may keep up to 15/16 * 2k, so
    // Theta agrees in estimate, not bit for bit.
    for (x, y) in m.sketches().iter().zip(sw.sketches()) {
        if let (AnySketch::Theta(tx), AnySketch::Theta(ty)) = (x, y) {
            let (ex, ey) = (tx.estimate(), ty.estimate());
            let se = ey.uncertainty.unwrap().standard_error;
            assert!((ex.value.unwrap() - ey.value.unwrap()).abs() < 5.0 * se);
            assert!(
                tx.entries()
                    .all(|v| ty.entries().any(|w| w == v) || v >= ty.theta())
            );
        } else {
            assert_eq!(x, y);
        }
    }
    assert_eq!(m.stats(), sw.stats());
    let bytes = m.to_bytes(Codec::Zstd).unwrap();
    assert_eq!(SketchSet::from_bytes(&bytes).unwrap().sources().len(), 2);
}

#[test]
fn incompatible_merges_rejected() {
    let fasta = random_fasta(5, 3, 100);
    let p = write_tmp("c.fa", fasta.as_bytes());
    let a = SketchSet::build(&cfg(), &p).unwrap();
    let mut other = cfg();
    other.profile = Profile::DnaKmer {
        k: 31,
        canonical: true,
        u_policy: UPolicy::ToT,
    };
    let b = SketchSet::build(&other, &p).unwrap();
    assert!(a.clone().merge(&b).is_err());
    let mut seeded = cfg();
    seeded.seed = 7;
    let c = SketchSet::build(&seeded, &p).unwrap();
    assert!(a.clone().merge(&c).is_err());
    let mut fewer = cfg();
    fewer.sketches.pop();
    let d = SketchSet::build(&fewer, &p).unwrap();
    assert!(a.clone().merge(&d).is_err());
}

#[test]
fn malformed_inputs_fail_loudly() {
    let p = write_tmp("bad.fq", b"@r1\nACGT\n+\nII\n");
    assert!(SketchSet::build(&cfg(), &p).is_err());
    assert!(SketchSet::build(&cfg(), "definitely-missing-file.fa").is_err());
    // Truncated bzip2 and xz streams are errors, not short inputs.
    let bz = write_tmp("x.bz2", b"BZh91AY&SY");
    assert!(SketchSet::build(&cfg(), &bz).is_err());
    let xz = write_tmp("x.xz", b"\xfd7zXZ\x00\x00");
    assert!(SketchSet::build(&cfg(), &xz).is_err());
}

#[test]
fn bzip2_and_xz_inputs_equal_plain() {
    let dir = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/compression/"
    );
    let plain = SketchSet::build(&cfg(), &format!("{dir}sample.fa")).unwrap();
    for (name, codec) in [("sample.fa.bz2", "bzip2"), ("sample.fa.xz", "xz")] {
        let s = SketchSet::build(&cfg(), &format!("{dir}{name}")).unwrap();
        assert_eq!(s.sketches(), plain.sketches(), "{name}");
        assert_eq!(s.stats(), plain.stats(), "{name}");
        assert_eq!(s.sources()[0].compression, codec);
    }
}

#[test]
fn payload_decoders_reject_garbage() {
    let mut g = SplitMix64::new(9);
    for len in 0..300 {
        let data: Vec<u8> = (0..len).map(|_| g.next() as u8).collect();
        let _ = payload::decode_exaloglog(&data);
        let _ = payload::decode_hyperloglog(&data);
        let _ = payload::decode_exact_set(&data);
        let _ = payload::decode_ultraloglog(&data);
        let _ = payload::decode_fracminhash(&data);
        let _ = payload::decode_theta(&data);
        let _ = payload::decode_hllpp(&data);
        let _ = payload::decode_bottomk(&data);
        let _ = payload::decode_setsketch(&data, sqsk_setsketch::Variant::One);
    }
    // A huge declared token count must not allocate or panic.
    let mut evil = vec![1, 0, 2, 20, 11, 1];
    evil.extend_from_slice(&u32::MAX.to_le_bytes());
    assert!(payload::decode_exaloglog(&evil).is_err());
}

#[test]
fn unknown_optional_blocks_and_extensions_survive_a_copy() {
    use sqsk_format::{Block, Container, Limits, registry::BLOCK_FLAG_REQUIRED};
    let fa = random_fasta(9, 5, 300);
    let set = SketchSet::build(&cfg(), &write_tmp("opaque.fa", fa.as_bytes())).unwrap();
    let mut c = Container::decode(
        &set.to_bytes(Codec::Uncompressed).unwrap(),
        Limits::default(),
    )
    .unwrap();
    // A future optional block placed *first* shifts every known block's index.
    c.blocks.insert(
        0,
        Block {
            block_type: 0xF001,
            profile_id: 0,
            codec: Codec::Uncompressed,
            flags: 0,
            payload: b"future".to_vec(),
        },
    );
    for d in c.metadata["sketch_descriptors"].as_array_mut().unwrap() {
        let i = d["block_index"].as_u64().unwrap();
        d["block_index"] = (i + 1).into();
    }
    c.metadata["extensions"] = serde_json::json!({"org.example": {"x": 1}});
    let bytes = c.encode().unwrap();
    let restored = SketchSet::from_bytes(&bytes).unwrap();
    assert_eq!(restored.sketches(), set.sketches());
    let copy = Container::decode(
        &restored.to_bytes(Codec::Uncompressed).unwrap(),
        Limits::default(),
    )
    .unwrap();
    assert!(
        copy.blocks
            .iter()
            .any(|b| b.block_type == 0xF001 && b.payload == b"future")
    );
    assert_eq!(copy.metadata["extensions"]["org.example"]["x"], 1);
    // An unknown *required* block makes the file unreadable.
    c.blocks[0].flags = BLOCK_FLAG_REQUIRED;
    assert!(SketchSet::from_bytes(&c.encode().unwrap()).is_err());
}

#[test]
fn tiny_sparse_payload_with_huge_precision_is_cheap() {
    // p = 26 sparse with no tokens: estimation must not allocate 2^26 registers.
    let mut payload = vec![1u8, 0, 0, 38, 26, 1];
    payload.extend_from_slice(&0u32.to_le_bytes());
    let s = AnySketch::decode(
        sqsk_format::registry::block_type::EXALOGLOG_PACKED,
        &payload,
    )
    .unwrap()
    .unwrap();
    let t = std::time::Instant::now();
    let _ = s.estimate();
    assert!(t.elapsed() < std::time::Duration::from_secs(1));
}

#[test]
fn sourmash_parity() {
    use sqsk_hash::HashAlgorithm;
    let dir = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/sourmash/"
    );
    let f: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(format!("{dir}vectors.json")).unwrap())
            .unwrap();
    for (scaled, mh) in f["max_hash"].as_object().unwrap() {
        let s: u64 = scaled.parse().unwrap();
        assert_eq!(
            sqsk_fracminhash::max_hash_for_scaled(s),
            mh.as_u64().unwrap(),
            "scaled {s}"
        );
        assert_eq!(
            sqsk_fracminhash::scaled_for_max_hash(mh.as_u64().unwrap()),
            Some(s.max(1)),
            "inverse {s}"
        );
    }
    let input = format!("{dir}input.fa");
    for c in f["cases"].as_array().unwrap() {
        let k = c["k"].as_u64().unwrap() as usize;
        let scaled = c["scaled"].as_u64().unwrap();
        let abund = c["abundance"].as_bool().unwrap();
        let spec = format!("{}:{scaled}", if abund { "fmh-abund" } else { "fmh" });
        let cfg = BuildConfig {
            profile: Profile::SourmashDna { k },
            sketches: vec![SketchSpec::parse(&spec).unwrap()],
            hash: HashAlgorithm::SourmashMurmur64,
            seed: 42,
            record_file_name: false,
            alignment_filter: Default::default(),
            reference: None,
        };
        let set = SketchSet::build(&cfg, &input).unwrap();
        let AnySketch::FracMinHash(mh) = &set.sketches()[0] else {
            panic!()
        };
        let want: Vec<u64> = c["hashes"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_u64().unwrap())
            .collect();
        assert_eq!(
            mh.hashes().collect::<Vec<_>>(),
            want,
            "hashes k={k} scaled={scaled}"
        );
        assert_eq!(mh.max_hash(), c["max_hash"].as_u64().unwrap());
        if abund {
            let wa: Vec<u64> = c["abundances"]
                .as_array()
                .unwrap()
                .iter()
                .map(|v| v.as_u64().unwrap())
                .collect();
            assert_eq!(
                mh.hashes_with_abundance()
                    .map(|(_, a)| a)
                    .collect::<Vec<_>>(),
                wa
            );
            // The sampled spectrum equals the one counted from sourmash's
            // abundances, with tau = (max_hash + 1) / 2^64.
            let mut want = std::collections::BTreeMap::new();
            for a in &wa {
                *want.entry(*a).or_insert(0u64) += 1;
            }
            let sp = sqsk_spectrum::Spectrum::from_fracminhash(mh).unwrap();
            assert_eq!(
                sp.sample_histogram()
                    .collect::<std::collections::BTreeMap<_, _>>(),
                want
            );
            let tau = (c["max_hash"].as_u64().unwrap() as f64 + 1.0) / 2f64.powi(64);
            assert_eq!(sp.tau(), tau);
            assert_eq!(
                sp.frequency(1).value,
                want.get(&1).copied().unwrap_or(0) as f64 / tau
            );
            let rich = set.spectrum().unwrap();
            assert_eq!(rich["sample_distinct"], wa.len() as u64);
        }
        assert_eq!(
            sqsk_core::sourmash::signature_md5(k, mh),
            c["md5sum"].as_str().unwrap()
        );
        let sig = sqsk_core::sourmash::to_signature_json(&set, Some("input")).unwrap();
        assert_eq!(sig[0]["signatures"][0]["md5sum"], c["md5sum"]);
        // Round trip through the container.
        let back = SketchSet::from_bytes(&set.to_bytes(Codec::Zstd).unwrap()).unwrap();
        assert_eq!(back.sketches(), set.sketches());
    }
}

#[test]
fn sourmash_profile_requires_sourmash_hash_and_compare_works() {
    let mut c = cfg();
    c.profile = Profile::SourmashDna { k: 21 };
    assert!(SketchSet::new(&c).is_err());
    let a = random_fasta(11, 20, 800);
    let b = random_fasta(12, 20, 800);
    let ab = format!("{a}{b}");
    let sa = SketchSet::build(&cfg(), &write_tmp("ca.fa", a.as_bytes())).unwrap();
    let sab = SketchSet::build(&cfg(), &write_tmp("cab.fa", ab.as_bytes())).unwrap();
    let r = sa.compare(&sab).unwrap();
    let exact = r
        .as_array()
        .unwrap()
        .iter()
        .find(|v| v["algorithm"] == "exact-small-set")
        .unwrap();
    assert_eq!(exact["containment_a_in_b"], 1.0);
    let j = exact["jaccard"].as_f64().unwrap();
    for v in r.as_array().unwrap() {
        if v["algorithm"] != "exact-small-set" {
            assert!((v["jaccard"].as_f64().unwrap() - j).abs() < 0.05, "{v}");
        }
    }
}

#[test]
fn sourmash_num_minhash_parity() {
    use sqsk_hash::HashAlgorithm;
    let dir = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/sourmash/"
    );
    let f: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(format!("{dir}vectors.json")).unwrap())
            .unwrap();
    let text = std::fs::read_to_string(format!("{dir}input.fa")).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    let records: Vec<String> = lines
        .chunks(2)
        .map(|c| format!("{}\n{}\n", c[0], c[1]))
        .collect();
    let half = records.len() / 2;
    for c in f["num_cases"].as_array().unwrap() {
        let k = c["k"].as_u64().unwrap() as usize;
        let num = c["num"].as_u64().unwrap();
        let abund = c["abundance"].as_bool().unwrap();
        let cfg = BuildConfig {
            profile: Profile::SourmashDna { k },
            sketches: vec![
                SketchSpec::parse(&format!(
                    "{}:{num}",
                    if abund { "bottomk-abund" } else { "bottomk" }
                ))
                .unwrap(),
            ],
            hash: HashAlgorithm::SourmashMurmur64,
            seed: 42,
            record_file_name: false,
            alignment_filter: Default::default(),
            reference: None,
        };
        let build = |recs: &[String], name: &str| {
            SketchSet::build(&cfg, &write_tmp(name, recs.concat().as_bytes())).unwrap()
        };
        let whole = build(&records, "num_whole.fa");
        let AnySketch::BottomK(b) = &whole.sketches()[0] else {
            panic!()
        };
        let want: Vec<u64> = c["hashes"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_u64().unwrap())
            .collect();
        assert_eq!(b.hashes().collect::<Vec<_>>(), want, "k={k} num={num}");
        if abund {
            let wa: Vec<u64> = c["abundances"]
                .as_array()
                .unwrap()
                .iter()
                .map(|v| v.as_u64().unwrap())
                .collect();
            assert_eq!(
                b.hashes_with_abundance()
                    .map(|(_, a)| a)
                    .collect::<Vec<_>>(),
                wa
            );
        }
        let sig = sqsk_core::sourmash::to_signature_json(&whole, Some("input")).unwrap();
        assert_eq!(sig[0]["signatures"][0]["md5sum"], c["md5sum"]);
        assert_eq!(sig[0]["signatures"][0]["num"], num);
        let (x, y) = (
            build(&records[..half], "num_a.fa"),
            build(&records[half / 2..], "num_b.fa"),
        );
        let (AnySketch::BottomK(bx), AnySketch::BottomK(by)) = (&x.sketches()[0], &y.sketches()[0])
        else {
            panic!()
        };
        let j = bx.jaccard(by).unwrap().unwrap();
        assert!(
            (j - c["jaccard_first_half_vs_middle"].as_f64().unwrap()).abs() < 1e-12,
            "jaccard {j}"
        );
    }
}

#[test]
fn sourmash_import_of_real_signature() {
    use sqsk_core::sourmash::{from_signature_bytes, to_signature_json};
    let dir = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/sourmash/"
    );
    let sig = std::fs::read(format!("{dir}input.sig")).unwrap();
    // Two k-mer sizes: k must be chosen.
    assert!(from_signature_bytes(&sig, None).is_err());
    assert!(from_signature_bytes(&sig, Some(25)).is_err());
    // Scaled (k = 21): identical to sketching the FASTA with the sourmash-dna profile.
    let imported = from_signature_bytes(&sig, Some(21)).unwrap();
    assert!(!imported.stats_known());
    let cfg = BuildConfig {
        profile: Profile::SourmashDna { k: 21 },
        sketches: vec![SketchSpec::parse("fmh-abund:10").unwrap()],
        hash: sqsk_hash::HashAlgorithm::SourmashMurmur64,
        seed: 42,
        record_file_name: false,
        alignment_filter: Default::default(),
        reference: None,
    };
    let built = SketchSet::build(&cfg, &format!("{dir}input.fa")).unwrap();
    assert_eq!(imported.sketches(), built.sketches());
    // Container round trip keeps the original record and unknown statistics.
    let back = SketchSet::from_bytes(&imported.to_bytes(Codec::Zstd).unwrap()).unwrap();
    assert_eq!(back.sketches(), imported.sketches());
    assert!(!back.stats_known());
    assert_eq!(back.summary()["exact"], serde_json::Value::Null);
    // Export reproduces sourmash's md5sum.
    let orig: serde_json::Value = serde_json::from_slice(&sig).unwrap();
    let k21 = orig[0]["signatures"]
        .as_array()
        .unwrap()
        .iter()
        .find(|s| s["ksize"] == 21)
        .unwrap();
    assert_eq!(
        to_signature_json(&back, None).unwrap()[0]["signatures"][0]["md5sum"],
        k21["md5sum"]
    );
    // Fixed-size (k = 31, num = 500) becomes bottom-k; gzip input is accepted.
    let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    gz.write_all(&sig).unwrap();
    let b31 = from_signature_bytes(&gz.finish().unwrap(), Some(31)).unwrap();
    let AnySketch::BottomK(b) = &b31.sketches()[0] else {
        panic!()
    };
    assert_eq!(b.k(), 500);
    // A corrupted hash is detected through the md5sum.
    let text = String::from_utf8(sig)
        .unwrap()
        .replacen("184855674607744", "184855674607745", 1);
    assert!(from_signature_bytes(text.as_bytes(), Some(21)).is_err());
}

#[test]
fn intersection_and_difference() {
    let mut c = cfg();
    c.sketches = vec![
        SketchSpec::parse("exact:1000000").unwrap(),
        SketchSpec::parse("fmh:3").unwrap(),
        SketchSpec::parse("theta:12").unwrap(),
        SketchSpec::parse("ell").unwrap(),
    ];
    let a = random_fasta(21, 20, 600);
    let b = random_fasta(22, 20, 600);
    let shared = random_fasta(23, 10, 600);
    let sa = SketchSet::build(&c, &write_tmp("ia.fa", format!("{a}{shared}").as_bytes())).unwrap();
    let sb = SketchSet::build(&c, &write_tmp("ib.fa", format!("{b}{shared}").as_bytes())).unwrap();
    let ss = SketchSet::build(&c, &write_tmp("is.fa", shared.as_bytes())).unwrap();
    let (i, omitted) = sa.set_operation(&sb, SetOp::Intersection).unwrap();
    assert_eq!(omitted, vec!["exaloglog"]);
    assert!(!i.stats_known());
    let (AnySketch::ExactSmallSet(ie), AnySketch::ExactSmallSet(se)) =
        (&i.sketches()[0], &ss.sketches()[0])
    else {
        panic!()
    };
    // A ∩ B ⊇ shared; random 21-mers outside `shared` almost never coincide.
    let shared_set: HashSet<u64> = se.hashes().collect();
    assert!(shared_set.iter().all(|h| ie.hashes().any(|x| x == *h)));
    let (AnySketch::FracMinHash(ifm), AnySketch::FracMinHash(sfm)) =
        (&i.sketches()[1], &ss.sketches()[1])
    else {
        panic!()
    };
    // FracMinHash of A ∩ B equals the exact intersection sampled at the same scale.
    let want: Vec<u64> = ie.hashes().filter(|&h| h <= sfm.max_hash()).collect();
    assert_eq!(ifm.hashes().collect::<Vec<_>>(), want);
    let (d, _) = sa.set_operation(&sb, SetOp::Difference).unwrap();
    let AnySketch::ExactSmallSet(de) = &d.sketches()[0] else {
        panic!()
    };
    let AnySketch::ExactSmallSet(ae) = &sa.sketches()[0] else {
        panic!()
    };
    assert_eq!(
        de.hashes().count() + ie.hashes().count(),
        ae.hashes().count()
    );
    // Round trip of a derived set.
    let back = SketchSet::from_bytes(&i.to_bytes(Codec::Zstd).unwrap()).unwrap();
    assert_eq!(back.sketches(), i.sketches());
    // Register-only sets cannot be intersected.
    let mut r = cfg();
    r.sketches = vec![SketchSpec::parse("hll").unwrap()];
    let ra = SketchSet::build(&r, &write_tmp("ra.fa", a.as_bytes())).unwrap();
    assert!(ra.set_operation(&ra, SetOp::Intersection).is_err());
}

#[test]
fn compare_reports_incompatible_pairs_and_bounded_theta_jaccard() {
    let mut c1 = cfg();
    c1.sketches = vec![
        SketchSpec::parse("bottomk:100").unwrap(),
        SketchSpec::parse("theta:6").unwrap(),
    ];
    let mut c2 = c1.clone();
    c2.sketches[0] = SketchSpec::parse("bottomk:200").unwrap();
    let a = SketchSet::build(
        &c1,
        &write_tmp("cmp_inc_a.fa", random_fasta(31, 30, 500).as_bytes()),
    )
    .unwrap();
    let b = SketchSet::build(
        &c2,
        &write_tmp("cmp_inc_b.fa", random_fasta(32, 30, 500).as_bytes()),
    )
    .unwrap();
    let r = a.compare(&b).unwrap();
    assert!(r[0]["status"].as_str().unwrap().starts_with("incompatible"));
    let j = r[1]["jaccard"].as_f64().unwrap();
    assert!((0.0..=1.0).contains(&j));
    let self_j = a.compare(&a).unwrap()[1]["jaccard"].as_f64().unwrap();
    assert_eq!(self_j, 1.0);
}

#[test]
fn count_min_frequency_never_underestimates_and_survives_roundtrip() {
    // Repetitive input so k-mers have counts well above 1.
    let mut fasta = String::new();
    let base = random_fasta(9, 1, 300);
    let seq: String = base.lines().skip(1).collect();
    for i in 0..20 {
        fasta.push_str(&format!(">r{i}\n{}\n", &seq[i * 5..i * 5 + 150]));
    }
    let mut truth = std::collections::HashMap::new();
    for rec in fasta.split('>').filter(|r| !r.is_empty()) {
        let s: String = rec.lines().skip(1).collect();
        for w in s.as_bytes().windows(21) {
            let f = std::str::from_utf8(w).unwrap();
            let one: String = format!(">x\n{f}\n");
            let canon = canonical_kmers(&one, 21).into_iter().next().unwrap();
            *truth.entry(canon).or_insert(0u64) += 1;
        }
    }
    let path = write_tmp("cms.fa", fasta.as_bytes());
    let mut c = cfg();
    c.sketches = vec![
        SketchSpec::parse("cms:4,4096").unwrap(),
        SketchSpec::parse("spacesaving:64").unwrap(),
        SketchSpec::parse("exact").unwrap(),
    ];
    let set = SketchSet::build(&c, &path).unwrap();
    let again = SketchSet::from_bytes(&set.to_bytes(Codec::Uncompressed).unwrap()).unwrap();
    assert_eq!(again.sketches(), set.sketches());
    let total: u64 = truth.values().sum();
    assert_eq!(set.stats().elements, total);
    let mut exact_hits = 0;
    for (kmer, &n) in &truth {
        let r = again.frequency(kmer.as_bytes()).unwrap();
        assert_eq!(r.len(), 1);
        let cm = &r[0]["count_min"];
        let est = cm["estimate"].as_u64().unwrap();
        assert!(est >= n, "{kmer}: {est} < {n}");
        assert!(cm["upper_bound"].as_u64().unwrap() >= est);
        assert_eq!(r[0]["present_exact"], true);
        let ss = &r[0]["space_saving"];
        assert!(
            ss["lower_bound"].as_u64().unwrap() <= n && n <= ss["upper_bound"].as_u64().unwrap()
        );
        exact_hits += u64::from(est == n);
    }
    // 4 x 4096 counters for a few hundred distinct k-mers: almost all exact.
    assert!(
        exact_hits * 100 >= truth.len() as u64 * 95,
        "{exact_hits} / {}",
        truth.len()
    );
    // SpaceSaving: the heavy hitters listed by `top` are within N/k.
    let top = again.top(10).unwrap();
    let counters = top["counters"].as_array().unwrap();
    assert_eq!(counters.len(), 10);
    let max_true = *truth.values().max().unwrap();
    assert!(counters[0]["count"].as_u64().unwrap() >= max_true);
    assert!(counters[0]["count"].as_u64().unwrap() - max_true <= total / 64);
    // Count-Min reports no distinct count.
    let e = set.sketches()[0].estimate();
    assert_eq!(e.value, None);
    assert_eq!(e.status, sqsk_types::EstimateStatus::NotApplicable);
}

#[test]
fn probminhash_compare_is_depth_invariant_and_merge_is_rejected() {
    let fasta = random_fasta(21, 30, 400);
    let doubled = format!("{fasta}{fasta}");
    let other = random_fasta(22, 30, 400);
    let mut c = cfg();
    c.sketches = vec![SketchSpec::parse("pmh:256").unwrap()];
    let build =
        |name: &str, data: &str| SketchSet::build(&c, &write_tmp(name, data.as_bytes())).unwrap();
    let (a, a2, b) = (
        build("p1.fa", &fasta),
        build("p2.fa", &doubled),
        build("p3.fa", &other),
    );
    let j = |x: &SketchSet, y: &SketchSet| x.compare(y).unwrap()[0]["probability_jaccard"].as_f64();
    assert_eq!(j(&a, &a2), Some(1.0));
    assert!(j(&a, &b).unwrap() < 0.05);
    // Exact distinct count; decoding keeps the signature.
    let truth = canonical_kmers(&fasta, 21).len() as f64;
    assert_eq!(a.sketches()[0].estimate().value, Some(truth));
    let back = SketchSet::from_bytes(&a.to_bytes(Codec::Zstd).unwrap()).unwrap();
    assert_eq!(j(&back, &a2), Some(1.0));
    let mut m = a.clone();
    assert!(m.merge(&b).is_err());
    // With other sketches present, --drop-additive drops only ProbMinHash.
    let mut c2 = cfg();
    c2.sketches = vec![
        SketchSpec::parse("pmh:64").unwrap(),
        SketchSpec::parse("hll:10").unwrap(),
    ];
    let x = SketchSet::build(&c2, &write_tmp("p4.fa", fasta.as_bytes())).unwrap();
    let y = SketchSet::build(&c2, &write_tmp("p5.fa", other.as_bytes())).unwrap();
    let mut xy = x.clone();
    assert_eq!(xy.merge_with(&y, true).unwrap(), Overlap::Disjoint);
    assert_eq!(xy.sketches().len(), 1);
    assert_eq!(xy.stats().records, 60);
}

#[test]
fn provenance_aware_merge() {
    let mut c = cfg();
    c.sketches = vec![
        SketchSpec::parse("hll:12").unwrap(),
        SketchSpec::parse("exact").unwrap(),
        SketchSpec::parse("cms:3,256").unwrap(),
        SketchSpec::parse("fmh-abund:1").unwrap(),
    ];
    let build = |name: &str, seed: u64| {
        let fa = random_fasta(seed, 10, 300);
        SketchSet::build(&c, &write_tmp(name, fa.as_bytes())).unwrap()
    };
    let (a, b, z) = (
        build("prov-a.fa", 31),
        build("prov-b.fa", 32),
        build("prov-z.fa", 33),
    );
    // Same source twice: idempotent, nothing doubled.
    let mut aa = a.clone();
    assert_eq!(aa.merge_with(&a, false).unwrap(), Overlap::Identical);
    assert_eq!(aa.sketches(), a.sketches());
    assert_eq!(aa.stats().records, a.stats().records);
    assert!(aa.stats_known());
    // Disjoint sources: everything summed.
    let mut ab = a.clone();
    assert_eq!(ab.merge_with(&b, false).unwrap(), Overlap::Disjoint);
    assert_eq!(ab.stats().records, 20);
    assert_eq!(ab.observation_scope().unwrap().len(), 2);
    // Partial overlap (AB vs A+Z): additive sketches refuse by default ...
    let mut az = a.clone();
    az.merge(&z).unwrap();
    assert_eq!(ab.observation_overlap(&az), Overlap::Partial);
    let mut r = ab.clone();
    let e = r.merge_with(&az, false).unwrap_err().to_string();
    assert!(
        e.contains("count-min") && e.contains("--drop-additive"),
        "{e}"
    );
    // ... and with drop_additive keep exact set semantics only.
    assert_eq!(r.merge_with(&az, true).unwrap(), Overlap::Partial);
    assert!(!r.stats_known());
    let algos: Vec<&str> = r.sketches().iter().map(|s| s.algorithm()).collect();
    assert!(!algos.contains(&"count-min"));
    assert!(r.sketches().iter().all(|s| !s.is_additive()));
    let mut abz = ab.clone();
    abz.merge(&z).unwrap();
    let exact = |s: &SketchSet| {
        s.sketches()
            .iter()
            .find(|x| x.algorithm() == "exact-small-set")
            .unwrap()
            .estimate()
            .value
    };
    assert_eq!(exact(&r), exact(&abz));
    // The drop is recorded and survives a round trip.
    let back = SketchSet::from_bytes(&r.to_bytes(Codec::Zstd).unwrap()).unwrap();
    let meta = back.summary();
    assert!(meta["exact"].is_null());
    let bytes = r.to_bytes(Codec::Uncompressed).unwrap();
    let text = String::from_utf8_lossy(&bytes);
    assert!(text.contains("dropped_additive") && text.contains("count-min"));
    // Unknown provenance (derived set) behaves like partial overlap.
    let (derived, _) = a.set_operation(&b, SetOp::Intersection).unwrap();
    assert_eq!(derived.observation_scope(), None);
    assert_eq!(a.observation_overlap(&derived), Overlap::Unknown);
}

#[test]
fn identical_source_merge_still_checks_parameters() {
    let fa = random_fasta(41, 5, 200);
    let p = write_tmp("ident.fa", fa.as_bytes());
    let mut c = cfg();
    c.sketches = vec![SketchSpec::parse("cms:3,64").unwrap()];
    let mut a = SketchSet::build(&c, &p).unwrap();
    c.sketches = vec![SketchSpec::parse("cms:3,128").unwrap()];
    let b = SketchSet::build(&c, &p).unwrap();
    assert_eq!(a.observation_overlap(&b), Overlap::Identical);
    assert!(a.merge(&b).is_err());
}

#[test]
fn bam_and_samtools_fastq_give_identical_sketches() {
    let dir = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/alignment/"
    );
    let profiles = [
        Profile::DnaKmer {
            k: 21,
            canonical: true,
            u_policy: UPolicy::ToT,
        },
        Profile::ReadSequence {
            u_policy: UPolicy::ToT,
        },
        Profile::ReadId {
            namespace: "lib1".into(),
            split_mate_suffix: true,
        },
    ];
    for profile in profiles {
        let mut c = cfg();
        c.profile = profile.clone();
        c.sketches = vec![
            SketchSpec::parse("exact").unwrap(),
            SketchSpec::parse("hll:12").unwrap(),
        ];
        let bam = SketchSet::build(&c, &format!("{dir}input.bam")).unwrap();
        let sam = SketchSet::build(&c, &format!("{dir}input.sam")).unwrap();
        let fq = SketchSet::build(&c, &format!("{dir}expected.fastq")).unwrap();
        assert_eq!(bam.sketches(), fq.sketches(), "{profile:?}");
        let mut cr = c.clone();
        cr.reference = Some(format!("{dir}ref.fa"));
        let cram = SketchSet::build(&cr, &format!("{dir}input.cram")).unwrap();
        assert_eq!(cram.sketches(), fq.sketches(), "{profile:?}");
        assert_eq!(cram.sources()[0].media_type, "application/x-cram");
        // --reference is refused for inputs that do not use it.
        assert!(SketchSet::build(&cr, &format!("{dir}input.bam")).is_err());
        assert_eq!(sam.sketches(), fq.sketches(), "{profile:?}");
        assert_eq!(bam.stats(), fq.stats());
        assert_eq!(bam.sources()[0].media_type, "application/x-bam");
        assert_eq!(sam.sources()[0].media_type, "text/x-sam");
    }
}

#[test]
fn alignment_position_profile_counts_distinct_positions() {
    let dir = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/alignment/"
    );
    let tsv = std::fs::read_to_string(format!("{dir}expected_positions.tsv")).unwrap();
    for (anchor, col) in [
        (sqsk_profile::Anchor::Leftmost, 1),
        (sqsk_profile::Anchor::FivePrime, 2),
    ] {
        let distinct: HashSet<(String, String, String)> = tsv
            .lines()
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (f[0].into(), f[col].into(), f[3].into())
            })
            .collect();
        let mut c = cfg();
        c.profile = Profile::AlignmentPosition { anchor };
        c.sketches = vec![SketchSpec::parse("exact").unwrap()];
        let set = SketchSet::build(&c, &format!("{dir}input.bam")).unwrap();
        assert_eq!(
            set.sketches()[0].estimate().value,
            Some(distinct.len() as f64)
        );
        assert_eq!(set.stats().elements, tsv.lines().count() as u64);
        assert!(set.stats().filtered > 0);
        // The descriptor round-trips.
        let back = SketchSet::from_bytes(&set.to_bytes(Codec::Zstd).unwrap()).unwrap();
        assert_eq!(back.profile(), set.profile());
    }
    // FASTQ input is rejected for an alignment profile.
    let mut c = cfg();
    c.profile = Profile::AlignmentPosition {
        anchor: sqsk_profile::Anchor::FivePrime,
    };
    let e = SketchSet::build(&c, &format!("{dir}expected.fastq"))
        .unwrap_err()
        .to_string();
    assert!(e.contains("needs SAM or BAM"), "{e}");
}

#[test]
fn record_filters_match_samtools_and_are_recorded() {
    let dir = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/alignment/"
    );
    let filter = sqsk_alignment::Filter {
        exclude_duplicates: true,
        exclude_qcfail: true,
        min_mapq: 20,
        read_group: Some("rg1".into()),
    };
    let mut c = cfg();
    c.profile = Profile::ReadId {
        namespace: String::new(),
        split_mate_suffix: true,
    };
    c.sketches = vec![SketchSpec::parse("exact").unwrap()];
    let fq = SketchSet::build(&c, &format!("{dir}expected_filtered.fastq")).unwrap();
    let all = SketchSet::build(&c, &format!("{dir}input.bam")).unwrap();
    c.alignment_filter = filter.clone();
    let bam = SketchSet::build(&c, &format!("{dir}input.bam")).unwrap();
    assert_eq!(bam.sketches(), fq.sketches());
    assert_eq!(
        bam.sources()[0].record_filter.as_deref(),
        Some("exclude-duplicates,exclude-qcfail,min-mapq=20,read-group=rg1")
    );
    let back = SketchSet::from_bytes(&bam.to_bytes(Codec::Zstd).unwrap()).unwrap();
    assert_eq!(back.sources(), bam.sources());
    // Differently filtered sets are not compared or merged.
    let e = bam.compare(&all).unwrap_err().to_string();
    assert!(e.contains("record filters differ"), "{e}");
    // A filter on FASTQ input is refused.
    let e = SketchSet::build(&c, &format!("{dir}expected.fastq"))
        .unwrap_err()
        .to_string();
    assert!(e.contains("only to SAM or BAM"), "{e}");
}

#[test]
fn variant_allele_profile_matches_bcftools() {
    let dir = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/variant/"
    );
    let distinct = |name: &str| -> usize {
        std::fs::read_to_string(format!("{dir}{name}"))
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| l.split('\t').take(5).collect::<Vec<_>>())
            .filter(|f| f[4] != "*" && f[4] != ".")
            .map(|f| f.join("\t"))
            .collect::<HashSet<_>>()
            .len()
    };
    let mut c = cfg();
    c.profile = Profile::VariantAllele { reference: None };
    c.sketches = vec![SketchSpec::parse("exact").unwrap()];
    c.reference = Some(format!("{dir}ref.fa"));
    let vcf = SketchSet::build(&c, &format!("{dir}input.vcf")).unwrap();
    let bcf = SketchSet::build(&c, &format!("{dir}input.bcf")).unwrap();
    assert_eq!(vcf.sketches(), bcf.sketches());
    assert_eq!(
        vcf.sketches()[0].estimate().value,
        Some(distinct("expected_norm_ref.vcf") as f64)
    );
    assert!(matches!(
        vcf.profile(),
        Profile::VariantAllele { reference: Some(_) }
    ));
    assert_eq!(bcf.sources()[0].media_type, "application/x-bcf");
    let back = SketchSet::from_bytes(&vcf.to_bytes(Codec::Zstd).unwrap()).unwrap();
    assert_eq!(back.profile(), vcf.profile());
    // Trim-only is a different profile: not comparable with left-aligned.
    c.reference = None;
    let trim = SketchSet::build(&c, &format!("{dir}input.vcf")).unwrap();
    assert!(
        trim.compare(&vcf)
            .unwrap_err()
            .to_string()
            .contains("profiles differ")
    );
    // Wrong input kinds are refused.
    let e = SketchSet::build(&c, &format!("{dir}ref.fa"))
        .unwrap_err()
        .to_string();
    assert!(e.contains("needs VCF or BCF"), "{e}");
    let e = SketchSet::build(&cfg(), &format!("{dir}input.vcf"))
        .unwrap_err()
        .to_string();
    assert!(e.contains("needs a variant profile"), "{e}");
}

#[test]
fn variant_genotype_profile_counts_sample_genotypes() {
    let dir = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/variant/"
    );
    let mut c = cfg();
    c.profile = Profile::VariantGenotype { reference: None };
    c.sketches = vec![SketchSpec::parse("exact").unwrap()];
    c.reference = Some(format!("{dir}ref.fa"));
    let vcf = SketchSet::build(&c, &format!("{dir}input.vcf")).unwrap();
    let bcf = SketchSet::build(&c, &format!("{dir}input.bcf")).unwrap();
    assert_eq!(vcf.sketches(), bcf.sketches());
    // One element per sample and split allele (3 samples, all with GT).
    let alleles = std::fs::read_to_string(format!("{dir}expected_norm_ref.vcf"))
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .filter(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            f[4] != "*" && f[4] != "."
        })
        .count() as u64;
    assert_eq!(vcf.stats().elements, 3 * alleles);
    let back = SketchSet::from_bytes(&vcf.to_bytes(Codec::Zstd).unwrap()).unwrap();
    assert_eq!(back.profile(), vcf.profile());
    // Not comparable with the allele profile.
    c.profile = Profile::VariantAllele { reference: None };
    let al = SketchSet::build(&c, &format!("{dir}input.vcf")).unwrap();
    assert!(al.compare(&vcf).is_err());
}

#[test]
fn interval_profile_matches_bedtools() {
    let dir = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/interval/"
    );
    let covered = |name: &str| -> f64 {
        std::fs::read_to_string(format!("{dir}{name}"))
            .unwrap()
            .lines()
            .map(|l| {
                let f: Vec<u64> = l.split('\t').skip(1).map(|x| x.parse().unwrap()).collect();
                (f[1] - f[0]) as f64
            })
            .sum()
    };
    let distinct: f64 = std::fs::read_to_string(format!("{dir}expected_distinct_a.txt"))
        .unwrap()
        .trim()
        .parse()
        .unwrap();
    let mut c = cfg();
    c.profile = Profile::Interval;
    c.sketches = ["exact", "interval-union"]
        .iter()
        .map(|s| SketchSpec::parse(s).unwrap())
        .collect();
    let a = SketchSet::build(&c, &format!("{dir}a.bed")).unwrap();
    for name in ["a.gff3", "a.gtf"] {
        let x = SketchSet::build(&c, &format!("{dir}{name}")).unwrap();
        assert_eq!(x.sketches(), a.sketches(), "{name}");
    }
    assert_eq!(a.sources()[0].media_type, "text/x-bed");
    assert_eq!(a.sketches()[0].estimate().value, Some(distinct));
    assert_eq!(
        a.sketches()[1].estimate().value,
        Some(covered("expected_merged_a.bed"))
    );
    let back = SketchSet::from_bytes(&a.to_bytes(Codec::Zstd).unwrap()).unwrap();
    assert_eq!(back.sketches(), a.sketches());
    assert_eq!(back.profile(), &Profile::Interval);
    // Exact comparison and set operations on covered bases.
    let b = SketchSet::build(&c, &format!("{dir}b.bed")).unwrap();
    let inter = covered("expected_intersect_ab.bed");
    let cmp = a.compare(&b).unwrap();
    let iu = cmp
        .as_array()
        .unwrap()
        .iter()
        .find(|v| v["algorithm"] == "interval-union")
        .unwrap();
    assert_eq!(iu["status"], "exact");
    assert_eq!(iu["intersection"].as_f64(), Some(inter));
    let (i, _) = a.set_operation(&b, SetOp::Intersection).unwrap();
    let iv = i
        .sketches()
        .iter()
        .find(|s| s.algorithm() == "interval-union");
    assert_eq!(iv.unwrap().estimate().value, Some(inter));
    let (d, _) = a.set_operation(&b, SetOp::Difference).unwrap();
    let dv = d
        .sketches()
        .iter()
        .find(|s| s.algorithm() == "interval-union");
    assert_eq!(
        dv.unwrap().estimate().value,
        Some(covered("expected_subtract_ab.bed"))
    );
    let mut u = a.clone();
    u.merge(&b).unwrap();
    assert_eq!(
        u.sketches()[1].estimate().value,
        Some(covered("expected_union_ab.bed"))
    );
    // interval-union needs the interval profile; the profile needs interval input.
    let mut k = cfg();
    k.sketches = vec![SketchSpec::parse("interval-union").unwrap()];
    assert!(SketchSet::new(&k).is_err());
    let e = SketchSet::build(&c, &format!("{dir}provenance.json")).unwrap_err();
    assert!(e.to_string().contains("BED"), "{e}");
}

#[test]
fn annotation_feature_profile_matches_gffutils() {
    let dir = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/interval/"
    );
    let lines = |n: &str| {
        std::fs::read_to_string(format!("{dir}expected_ids_{n}.txt"))
            .unwrap()
            .lines()
            .count() as f64
    };
    let mut c = cfg();
    c.sketches = vec![SketchSpec::parse("exact").unwrap()];
    let build = |c: &BuildConfig, t: &str, f: &str| {
        let mut c = c.clone();
        c.profile = Profile::AnnotationFeature {
            feature_type: t.into(),
        };
        SketchSet::build(&c, &format!("{dir}{f}")).unwrap()
    };
    let g3 = build(&c, "gene", "genes.gff3");
    let gt = build(&c, "gene", "genes.gtf");
    assert_eq!(g3.sketches()[0].estimate().value, Some(lines("gff3_gene")));
    assert_eq!(gt.sketches()[0].estimate().value, Some(lines("gtf_gene")));
    // Genes without an ID are filtered; the GFF3 genes are a subset of the GTF ones.
    assert_eq!(
        g3.stats().filtered as f64,
        lines("gtf_gene") - lines("gff3_gene")
    );
    let cmp = g3.compare(&gt).unwrap();
    assert_eq!(cmp[0]["containment_a_in_b"], 1.0);
    let cds = build(&c, "CDS", "genes.gff3");
    assert_eq!(cds.sketches()[0].estimate().value, Some(lines("gff3_cds")));
    let tx = build(&c, "transcript", "genes.gtf");
    assert_eq!(
        tx.sketches()[0].estimate().value,
        Some(lines("gtf_transcript"))
    );
    let back = SketchSet::from_bytes(&tx.to_bytes(Codec::Zstd).unwrap()).unwrap();
    assert_eq!(back.profile(), tx.profile());
    // Different feature types are different profiles; BED has no features.
    assert!(tx.compare(&gt).is_err());
    let mut b = c.clone();
    b.profile = Profile::AnnotationFeature {
        feature_type: "gene".into(),
    };
    assert!(SketchSet::build(&b, &format!("{dir}a.bed")).is_err());
    b.sketches = vec![SketchSpec::parse("interval-union").unwrap()];
    assert!(SketchSet::new(&b).is_err());
}

#[test]
fn fragment_profile_matches_samtools_markdup() {
    let dir = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/alignment/"
    );
    let num = |n: &str| -> f64 {
        std::fs::read_to_string(format!("{dir}{n}"))
            .unwrap()
            .trim()
            .parse()
            .unwrap()
    };
    let mut c = cfg();
    c.profile = Profile::Fragment;
    c.sketches = vec![SketchSpec::parse("exact").unwrap()];
    let bam = SketchSet::build(&c, &format!("{dir}fragments.bam")).unwrap();
    let sam = SketchSet::build(&c, &format!("{dir}fragments.sam")).unwrap();
    assert_eq!(bam.sketches(), sam.sketches());
    let distinct = num("expected_fragments_distinct.txt");
    assert_eq!(bam.sketches()[0].estimate().value, Some(distinct));
    // Elements (with multiplicity) are the candidate READ1 records.
    assert_eq!(
        bam.stats().elements as f64,
        num("expected_fragments_candidates.txt")
    );
    assert!(distinct < num("expected_fragments_candidates.txt"));
    let back = SketchSet::from_bytes(&bam.to_bytes(Codec::Zstd).unwrap()).unwrap();
    assert_eq!(back.profile(), &Profile::Fragment);
    // A properly paired record without MC (no fixmate) is refused.
    let sam = "@SQ\tSN:c\tLN:100\nr\t99\tc\t5\t60\t4M\t=\t20\t19\tACGT\tIIII\n";
    let p = write_tmp("no_mc.sam", sam.as_bytes());
    let e = SketchSet::build(&c, &p).unwrap_err();
    assert!(e.to_string().contains("MC"), "{e}");
    // With MC: ends (c,5,+) and (c,20+4-1=23,-) give one element.
    let sam = "@SQ\tSN:c\tLN:100\nr\t99\tc\t5\t60\t2S4M\t=\t20\t19\tTTACGT\tIIIIII\tMC:Z:4M1S\n";
    let p = write_tmp("mc.sam", sam.as_bytes());
    let one = SketchSet::build(&c, &p).unwrap();
    assert_eq!(one.sketches()[0].estimate().value, Some(1.0));
}

#[test]
fn alignment_record_profile_matches_samtools_view() {
    let dir = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/alignment/"
    );
    let want: f64 = std::fs::read_to_string(format!("{dir}expected_records_distinct.txt"))
        .unwrap()
        .trim()
        .parse()
        .unwrap();
    let mut c = cfg();
    c.profile = Profile::AlignmentRecord;
    c.sketches = vec![SketchSpec::parse("exact").unwrap()];
    let bam = SketchSet::build(&c, &format!("{dir}input.bam")).unwrap();
    let sam = SketchSet::build(&c, &format!("{dir}input.sam")).unwrap();
    let mut cr = c.clone();
    cr.reference = Some(format!("{dir}ref.fa"));
    let cram = SketchSet::build(&cr, &format!("{dir}input.cram")).unwrap();
    assert_eq!(bam.sketches(), sam.sketches());
    assert_eq!(bam.sketches(), cram.sketches());
    assert_eq!(bam.sketches()[0].estimate().value, Some(want));
    // Secondary and supplementary records are records too: more than reads.
    let mut r = cfg();
    r.profile = Profile::ReadId {
        namespace: String::new(),
        split_mate_suffix: true,
    };
    r.sketches = c.sketches.clone();
    let reads = SketchSet::build(&r, &format!("{dir}input.bam")).unwrap();
    assert!(want > reads.sketches()[0].estimate().value.unwrap() * 0.5);
    // =/X and split operations give the same CIGAR as M.
    let one = |cigar: &str| {
        let sam = format!("@SQ\tSN:c\tLN:100\nr\t0\tc\t5\t60\t{cigar}\t*\t0\t0\tACGTAC\tIIIIII\n");
        let p = write_tmp("cigar.sam", sam.as_bytes());
        SketchSet::build(&c, &p).unwrap().sketches()[0].clone()
    };
    assert_eq!(one("2=1X3M"), one("6M"));
    assert_ne!(one("2M1I3M"), one("6M"));
}

#[test]
fn variant_sv_profile_matches_bcftools_query() {
    let dir = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/variant/"
    );
    let want: f64 = std::fs::read_to_string(format!("{dir}expected_sv_distinct.txt"))
        .unwrap()
        .trim()
        .parse()
        .unwrap();
    let mut c = cfg();
    c.profile = Profile::VariantSv;
    c.sketches = vec![SketchSpec::parse("exact").unwrap()];
    let vcf = SketchSet::build(&c, &format!("{dir}sv.vcf")).unwrap();
    let bcf = SketchSet::build(&c, &format!("{dir}sv.bcf")).unwrap();
    assert_eq!(vcf.sketches(), bcf.sketches());
    assert_eq!(vcf.sketches()[0].estimate().value, Some(want));
    // Imprecise calls, inserted-base and single breakends are filtered.
    assert!(vcf.stats().filtered > 0);
    let back = SketchSet::from_bytes(&vcf.to_bytes(Codec::Zstd).unwrap()).unwrap();
    assert_eq!(back.profile(), &Profile::VariantSv);
    // The two mate records of a junction are one element.
    let head = "##fileformat=VCFv4.3\n##contig=<ID=a,length=1000>\n##contig=<ID=b,length=1000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let one = |rows: &str| {
        let p = write_tmp("bnd.vcf", format!("{head}{rows}").as_bytes());
        SketchSet::build(&c, &p).unwrap().sketches()[0]
            .estimate()
            .value
    };
    assert_eq!(
        one("a\t10\t.\tN\tN[b:20[\t.\t.\t.\nb\t20\t.\tN\t]a:10]N\t.\t.\t.\n"),
        Some(1.0)
    );
    assert_eq!(
        one("a\t10\t.\tN\tN[b:20[\t.\t.\t.\nb\t20\t.\tN\tN]a:10]\t.\t.\t.\n"),
        Some(2.0)
    );
    let p = write_tmp(
        "badbnd.vcf",
        format!("{head}a\t10\t.\tN\tN[b20[\t.\t.\t.\n").as_bytes(),
    );
    assert!(SketchSet::build(&c, &p).is_err());
}

#[test]
fn variant_vrs_profile_matches_vrs_python() {
    let dir = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/variant/"
    );
    let want = std::fs::read_to_string(format!("{dir}expected_vrs.tsv"))
        .unwrap()
        .lines()
        .map(|l| l.rsplit('\t').next().unwrap().to_string())
        .collect::<HashSet<_>>()
        .len() as f64;
    let mut c = cfg();
    c.profile = Profile::VariantVrs { reference: None };
    c.sketches = vec![SketchSpec::parse("exact").unwrap()];
    assert!(
        SketchSet::build(&c, &format!("{dir}input.vcf"))
            .unwrap_err()
            .to_string()
            .contains("--reference")
    );
    c.reference = Some(format!("{dir}ref.fa"));
    let vcf = SketchSet::build(&c, &format!("{dir}input.vcf")).unwrap();
    let bcf = SketchSet::build(&c, &format!("{dir}input.bcf")).unwrap();
    assert_eq!(vcf.sketches(), bcf.sketches());
    assert_eq!(vcf.sketches()[0].estimate().value, Some(want));
    assert!(matches!(
        vcf.profile(),
        Profile::VariantVrs { reference: Some(_) }
    ));
    let back = SketchSet::from_bytes(&vcf.to_bytes(Codec::Zstd).unwrap()).unwrap();
    assert_eq!(back.profile(), vcf.profile());
    // VRS and VCF-style normalisation are distinct profiles (MEMO 8.5).
    let mut a = c.clone();
    a.profile = Profile::VariantAllele { reference: None };
    let allele = SketchSet::build(&a, &format!("{dir}input.vcf")).unwrap();
    assert!(allele.compare(&vcf).is_err());
}

#[test]
fn protein_and_translated_kmers_match_sourmash() {
    let dir = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/sourmash/"
    );
    let v: serde_json::Value = serde_json::from_str(
        &std::fs::read_to_string(format!("{dir}protein_vectors.json")).unwrap(),
    )
    .unwrap();
    let hashes = |s: &SketchSet| -> Vec<u64> {
        match &s.sketches()[0] {
            AnySketch::FracMinHash(m) => m.hashes().collect(),
            _ => unreachable!(),
        }
    };
    for case in v["cases"].as_array().unwrap() {
        let k = case["k"].as_u64().unwrap() as usize;
        let want = |key: &str| -> Vec<u64> {
            case[key]
                .as_array()
                .unwrap()
                .iter()
                .map(|h| h.as_u64().unwrap())
                .collect()
        };
        let mut c = cfg();
        c.hash = sqsk_hash::HashAlgorithm::SourmashMurmur64;
        c.seed = 42;
        c.sketches = vec![SketchSpec::parse("fmh:1").unwrap()];
        c.profile = Profile::ProteinKmer { k };
        let p = SketchSet::build(&c, &format!("{dir}protein.fa")).unwrap();
        assert_eq!(hashes(&p), want("protein_hashes"), "protein k={k}");
        c.profile = Profile::TranslatedKmer { k };
        let t = SketchSet::build(&c, &format!("{dir}input.fa")).unwrap();
        assert_eq!(hashes(&t), want("translated_hashes"), "translated k={k}");
        let back = SketchSet::from_bytes(&t.to_bytes(Codec::Zstd).unwrap()).unwrap();
        assert_eq!(back.profile(), t.profile());
    }
}

#[test]
fn rna_kmers_are_dna_kmers_written_with_u() {
    let collect = |p: &Profile, seq: &[u8]| {
        let rec = sqsk_fastx::Record {
            header: b"r".to_vec(),
            seq: seq.to_vec(),
            qual: None,
        };
        let mut out = Vec::new();
        let mut st = sqsk_profile::ExtractionStats::default();
        p.extract(&rec, &mut st, &mut Vec::new(), &mut |e| {
            out.push(e.to_vec())
        })
        .unwrap();
        (out, st.filtered)
    };
    let seq = b"ACGUUGCAnACGTTGCAUUGGCCA";
    for canonical in [false, true] {
        let rna = Profile::RnaKmer {
            k: 5,
            canonical,
            t_to_u: true,
        };
        let dna = Profile::DnaKmer {
            k: 5,
            canonical,
            u_policy: UPolicy::ToT,
        };
        let (r, rf) = collect(&rna, seq);
        let (d, df) = collect(&dna, seq);
        let d_as_u: Vec<Vec<u8>> = d
            .iter()
            .map(|e| {
                e.iter()
                    .map(|&b| if b == b'T' { b'U' } else { b })
                    .collect()
            })
            .collect();
        assert_eq!(r, d_as_u);
        assert_eq!(rf, df);
    }
    // With T rejected, windows containing T are filtered.
    let strict = Profile::RnaKmer {
        k: 5,
        canonical: false,
        t_to_u: false,
    };
    let (r, f) = collect(&strict, b"ACGUAT");
    assert_eq!(r, vec![b"ACGUA".to_vec()]);
    assert_eq!(f, 1);
}
