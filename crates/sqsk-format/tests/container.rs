//! Container round trips, determinism and corruption detection.

use proptest::prelude::*;
use sqsk_format::registry::{BLOCK_FLAG_REQUIRED, Codec, block_type};
use sqsk_format::*;

fn sample(codec: Codec) -> Container {
    let mut meta = empty_metadata("0.0.1");
    meta["source"] = serde_json::json!({"media_type": "text/x-fasta", "byte_length": canonical_json::u64_value(u64::MAX)});
    Container {
        metadata: meta,
        blocks: vec![
            Block {
                block_type: block_type::EXALOGLOG_PACKED,
                profile_id: 0,
                codec,
                flags: BLOCK_FLAG_REQUIRED,
                payload: (0..5000u32).flat_map(|i| (i % 7).to_le_bytes()).collect(),
            },
            Block {
                block_type: block_type::EXTENSION_FIRST + 3,
                profile_id: 1,
                codec: Codec::Uncompressed,
                flags: 0,
                payload: b"opaque".to_vec(),
            },
            Block {
                block_type: block_type::HYPERLOGLOG,
                profile_id: 0,
                codec,
                flags: BLOCK_FLAG_REQUIRED,
                payload: vec![],
            },
        ],
    }
}

#[test]
fn roundtrip_all_codecs_and_determinism() {
    for codec in [Codec::Uncompressed, Codec::Zstd, Codec::Gzip] {
        let c = sample(codec);
        let a = c.encode().unwrap();
        let b = c.encode().unwrap();
        assert_eq!(a, b, "deterministic {codec:?}");
        let d = Container::decode(&a, Limits::default()).unwrap();
        assert_eq!(d, c, "roundtrip {codec:?}");
        // re-encoding a decoded container is byte identical (unknown optional block preserved)
        assert_eq!(d.encode().unwrap(), a);
        assert_eq!(&a[..4], b"SQSK");
    }
}

#[test]
fn every_single_byte_corruption_is_detected() {
    let bytes = sample(Codec::Zstd).encode().unwrap();
    for i in 0..bytes.len() {
        let mut bad = bytes.clone();
        bad[i] ^= 0x01;
        assert!(
            Container::decode(&bad, Limits::default()).is_err(),
            "flip at {i} undetected"
        );
    }
    for cut in [0, 10, 31, 40, bytes.len() - 1] {
        assert!(Container::decode(&bytes[..cut], Limits::default()).is_err());
    }
}

#[test]
fn random_access_reads_only_requested_block() {
    let bytes = sample(Codec::Gzip).encode().unwrap();
    let mut r = Reader::open(std::io::Cursor::new(&bytes), Limits::default()).unwrap();
    assert_eq!(r.entries().len(), 3);
    assert_eq!(r.read_block(1).unwrap(), b"opaque");
    assert_eq!(r.metadata()["format_version"], FORMAT_VERSION);
}

#[test]
fn limits_and_required_semantics() {
    let bytes = sample(Codec::Zstd).encode().unwrap();
    let tight = Limits {
        max_block_len: 100,
        ..Limits::default()
    };
    assert!(matches!(
        Container::decode(&bytes, tight),
        Err(FormatError::LimitExceeded(_))
    ));
    let tight = Limits {
        max_blocks: 2,
        ..Limits::default()
    };
    assert!(Container::decode(&bytes, tight).is_err());
    // unknown required block type is rejected
    let mut c = sample(Codec::Uncompressed);
    c.blocks[1].flags = BLOCK_FLAG_REQUIRED;
    let bytes = c.encode().unwrap();
    assert!(matches!(
        Container::decode(&bytes, Limits::default()),
        Err(FormatError::Unsupported(_))
    ));
    // unknown required feature is rejected
    let mut c = sample(Codec::Uncompressed);
    c.metadata["required_features"] = serde_json::json!(["time-travel"]);
    assert!(c.encode().is_err());
    // missing field
    let mut c = sample(Codec::Uncompressed);
    c.metadata.as_object_mut().unwrap().remove("provenance");
    assert!(c.encode().is_err());
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(48))]
    #[test]
    fn arbitrary_payloads_roundtrip(payloads in proptest::collection::vec(proptest::collection::vec(any::<u8>(), 0..2000), 0..6), z in 0u16..3) {
        let codec = Codec::from_id(z).unwrap();
        let c = Container {
            metadata: empty_metadata("x"),
            blocks: payloads.into_iter().map(|p| Block { block_type: block_type::EXACT_SMALL_SET, profile_id: 0, codec, flags: 0, payload: p }).collect(),
        };
        let bytes = c.encode().unwrap();
        prop_assert_eq!(Container::decode(&bytes, Limits::default()).unwrap(), c);
    }

    #[test]
    fn garbage_never_panics(data in proptest::collection::vec(any::<u8>(), 0..400)) {
        let _ = Container::decode(&data, Limits::default());
        let mut d = data.clone();
        if d.len() >= 4 { d[..4].copy_from_slice(b"SQSK"); }
        let _ = Container::decode(&d, Limits::default());
    }
}
