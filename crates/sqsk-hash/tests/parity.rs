//! Parity against external reference implementations (mmh3, xxhash, sourmash,
//! Python hashlib/hmac). Fixtures: tests/reference-parity/hash/vectors.json.

use serde_json::Value;
use sqsk_hash::*;

fn fixtures() -> Value {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/hash/vectors.json"
    );
    serde_json::from_str(&std::fs::read_to_string(path).expect("fixture")).expect("json")
}

fn hex(b: &[u8]) -> String {
    b.iter().map(|x| format!("{x:02x}")).collect()
}

fn unhex(s: &str) -> Vec<u8> {
    (0..s.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&s[i..i + 2], 16).unwrap())
        .collect()
}

fn num(v: &Value) -> u128 {
    v.as_str().unwrap().parse().unwrap()
}

#[test]
fn reference_parity() {
    let f = fixtures();
    let cases = f["cases"].as_array().unwrap();
    assert!(cases.len() >= 8);
    for c in cases {
        let data = unhex(c["input_hex"].as_str().unwrap());
        for m in c["murmur3_x64_128"].as_array().unwrap() {
            let seed = m["seed"].as_u64().unwrap() as u32;
            let (h1, h2) = murmur3_x64_128(&data, seed);
            assert_eq!(
                h1 as u128,
                num(&m["h1"]),
                "murmur h1 len={} seed={seed}",
                data.len()
            );
            assert_eq!(
                h2 as u128,
                num(&m["h2"]),
                "murmur h2 len={} seed={seed}",
                data.len()
            );
        }
        for x in c["xxh3_64"].as_array().unwrap() {
            assert_eq!(
                xxh3_64(&data, x["seed"].as_u64().unwrap()) as u128,
                num(&x["value"])
            );
        }
        for x in c["xxh3_128"].as_array().unwrap() {
            assert_eq!(
                xxh3_128(&data, x["seed"].as_u64().unwrap()),
                num(&x["value"])
            );
        }
        assert_eq!(hex(&sha256(&data)), c["sha256"].as_str().unwrap());
        assert_eq!(
            hex(&hmac_sha256(b"sqsk-test-key", &data)),
            c["hmac_sha256_key_sqsk"].as_str().unwrap()
        );
    }
    for s in f["sourmash_hash_murmur"].as_array().unwrap() {
        let k = s["kmer"].as_str().unwrap();
        let h = ElementHasher::new(HashAlgorithm::SourmashMurmur64, 42, "dna-kmer").unwrap();
        assert_eq!(
            h.hash(k.as_bytes()) as u128,
            num(&s["hash"]),
            "sourmash {k}"
        );
    }
}
