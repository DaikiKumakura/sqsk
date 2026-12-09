//! Property and unit tests for the hash registry.
use proptest::prelude::*;
use sqsk_hash::*;

proptest! {
    #[test]
    fn oneshot_equals_streaming(data in proptest::collection::vec(any::<u8>(), 0..600), seed in any::<u64>()) {
        let h = ElementHasher::new(HashAlgorithm::Xxh3_64, seed, "dna-kmer").unwrap();
        let mut whole = Vec::new();
        whole.extend_from_slice(&8u32.to_le_bytes());
        whole.extend_from_slice(b"dna-kmer");
        whole.extend_from_slice(&data);
        prop_assert_eq!(h.hash(&data), xxh3_64(&whole, seed));
    }

    #[test]
    fn domain_separation(data in proptest::collection::vec(any::<u8>(), 0..64)) {
        let a = ElementHasher::new(HashAlgorithm::Xxh3_64, 0, "dna-kmer").unwrap();
        let b = ElementHasher::new(HashAlgorithm::Xxh3_64, 0, "read-id").unwrap();
        // Deterministic and domain dependent (collision probability 2^-64 per case).
        prop_assert_eq!(a.hash(&data), a.hash(&data));
        prop_assert_ne!(a.hash(&data), b.hash(&data));
    }

    #[test]
    fn streaming_sha_matches_oneshot(data in proptest::collection::vec(any::<u8>(), 0..512), cut in 0usize..512) {
        let cut = cut.min(data.len());
        let mut s = Sha256Stream::new();
        s.update(&data[..cut]);
        s.update(&data[cut..]);
        prop_assert_eq!(s.finalize(), sha256(&data));
    }

    #[test]
    fn ambiguous_domain_boundaries_do_not_collide(x in "[a-z]{1,8}", y in "[a-z]{1,8}") {
        // ("ab","c") and ("a","bc") must hash differently thanks to the length prefix.
        let joined = format!("{x}{y}");
        let a = ElementHasher::new(HashAlgorithm::Xxh3_64, 0, &x).unwrap();
        let b = ElementHasher::new(HashAlgorithm::Xxh3_64, 0, &joined).unwrap();
        prop_assert_ne!(a.hash(y.as_bytes()), b.hash(b""));
    }
}

#[test]
fn registry_roundtrip() {
    for id in 1..=5u16 {
        let a = HashAlgorithm::from_id(id).unwrap();
        assert_eq!(a as u16, id);
        assert_eq!(HashAlgorithm::from_name(a.name()), Some(a));
    }
    assert!(HashAlgorithm::from_id(0).is_none());
}

#[test]
fn invalid_configurations_rejected() {
    assert!(ElementHasher::new(HashAlgorithm::Sha256, 0, "d").is_err());
    assert!(ElementHasher::new(HashAlgorithm::HmacSha256_64, 0, "d").is_err());
    assert!(ElementHasher::new(HashAlgorithm::SourmashMurmur64, 1 << 33, "d").is_err());
    let k1 = ElementHasher::keyed(b"k1", "d");
    let k2 = ElementHasher::keyed(b"k2", "d");
    assert_ne!(k1.hash(b"ACGT"), k2.hash(b"ACGT"));
}

#[test]
fn collision_math() {
    assert!(
        (collision_probability(1e9, 64) - (-(-(1e9f64 * (1e9 - 1.0)) / 2f64.powi(65)).exp_m1()))
            .abs()
            < 1e-15
    );
    assert!(
        collision_probability(2f64.powi(32), 64) > 0.39
            && collision_probability(2f64.powi(32), 64) < 0.40
    );
    assert_eq!(expected_collisions(1.0, 64), 0.0);
}

#[test]
fn splitmix_known_sequence() {
    // Reference values of SplitMix64 seeded with 0 (Vigna, prng.di.unimi.it/splitmix64.c).
    let mut g = SplitMix64::new(0);
    assert_eq!(g.next(), 0xe220_a839_7b1d_cdaf);
    assert_eq!(g.next(), 0x6e78_9e6a_a1b9_65f4);
}
