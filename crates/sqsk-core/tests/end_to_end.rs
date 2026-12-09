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
            SketchSpec::parse("exact:1000000").unwrap(),
        ],
        hash: sqsk_hash::HashAlgorithm::Xxh3_64,
        seed: 0,
        record_file_name: false,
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
    let exact = set.sketches()[3].estimate();
    assert_eq!(exact.value, Some(truth));
    // ELL, HLL and ULL within 5 standard errors
    for s in &set.sketches()[..3] {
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
    assert_eq!(m.sketches(), sw.sketches());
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
    let bz = write_tmp("x.bz2", b"BZh91AY&SY");
    let e = SketchSet::build(&cfg(), &bz).unwrap_err().to_string();
    assert!(e.contains("bzip2"), "{e}");
}

#[test]
fn payload_decoders_reject_garbage() {
    let mut g = SplitMix64::new(9);
    for len in 0..300 {
        let data: Vec<u8> = (0..len).map(|_| g.next() as u8).collect();
        let _ = payload::decode_exaloglog(&data);
        let _ = payload::decode_hyperloglog(&data);
        let _ = payload::decode_exact_set(&data);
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
