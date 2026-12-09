//! HyperLogLog++: zetasketch parity, merge, validation and accuracy.

use serde_json::Value;
use sqsk_hash::SplitMix64;
use sqsk_hllpp::*;
use sqsk_types::Mergeable;

fn fixtures() -> Value {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/hllpp/vectors.json"
    );
    serde_json::from_str(&std::fs::read_to_string(path).expect("fixture")).expect("json")
}

fn build(p: u8, sp: u8, seed: u64, n: usize) -> HyperLogLogPlusPlus {
    let mut g = SplitMix64::new(seed);
    let mut s = HyperLogLogPlusPlus::new(p, sp).unwrap();
    for _ in 0..n {
        let h = g.next();
        let r = g.next();
        s.add(if r.is_multiple_of(8) {
            h >> ((r >> 3) % 64)
        } else {
            h
        });
    }
    s
}

fn check(s: &HyperLogLogPlusPlus, c: &Value, what: &str) {
    let normal = matches!(s.repr(), Repr::Normal(_));
    assert_eq!(
        if normal { "normal" } else { "sparse" },
        c["repr"].as_str().unwrap(),
        "repr {what}"
    );
    if let Repr::Normal(r) = s.repr() {
        let hex: String = r.iter().map(|b| format!("{b:02x}")).collect();
        assert_eq!(hex, c["registers"].as_str().unwrap(), "registers {what}");
    }
    assert_eq!(
        s.estimate().value,
        Some(c["estimate"].as_f64().unwrap()),
        "estimate {what}"
    );
}

#[test]
fn zetasketch_parity() {
    let f = fixtures();
    let cases = f["cases"].as_array().unwrap();
    assert_eq!(cases.len(), 48);
    for c in cases {
        let (p, sp) = (
            c["p"].as_u64().unwrap() as u8,
            c["sp"].as_u64().unwrap() as u8,
        );
        let seed: u64 = c["seed"].as_str().unwrap().parse().unwrap();
        let n = c["n"].as_u64().unwrap() as usize;
        check(&build(p, sp, seed, n), c, &format!("p={p} sp={sp} n={n}"));
    }
    for c in f["merges"].as_array().unwrap() {
        let (p, sp) = (
            c["p"].as_u64().unwrap() as u8,
            c["sp"].as_u64().unwrap() as u8,
        );
        let mut a = build(p, sp, 1, c["na"].as_u64().unwrap() as usize);
        a.merge(&build(p, sp, 2, c["nb"].as_u64().unwrap() as usize))
            .unwrap();
        check(&a, c, &format!("merge {c}"));
    }
}

#[test]
fn validation_and_roundtrip() {
    assert!(HyperLogLogPlusPlus::new(9, 15).is_err());
    assert!(HyperLogLogPlusPlus::new(12, 11).is_err());
    assert!(HyperLogLogPlusPlus::new(12, 26).is_err());
    for n in [0, 50, 5000] {
        let s = build(12, 17, 3, n);
        assert_eq!(
            HyperLogLogPlusPlus::from_parts(12, 17, s.repr().clone()).unwrap(),
            s
        );
    }
    assert!(HyperLogLogPlusPlus::from_parts(12, 17, Repr::Normal(vec![0; 10])).is_err());
    assert!(HyperLogLogPlusPlus::from_parts(12, 17, Repr::Normal(vec![60; 4096])).is_err());
    let bad = Repr::Sparse {
        data: vec![5, 3],
        buffer: Default::default(),
    };
    assert!(HyperLogLogPlusPlus::from_parts(12, 17, bad).is_err());
    let mut a = build(12, 17, 1, 10);
    assert!(a.merge(&build(12, 18, 1, 10)).is_err());
}

#[test]
fn statistical_accuracy() {
    let (p, trials, n) = (12u8, 200, 100_000usize);
    let rse = 1.04 / 64.0;
    let mut errs = Vec::new();
    for t in 0..trials {
        let mut g = SplitMix64::new(500 + t as u64);
        let mut s = HyperLogLogPlusPlus::new(p, 17).unwrap();
        for _ in 0..n {
            s.add(g.next());
        }
        errs.push(s.estimate().value.unwrap() / n as f64 - 1.0);
    }
    let mean = errs.iter().sum::<f64>() / trials as f64;
    let rmse = (errs.iter().map(|e| e * e).sum::<f64>() / trials as f64).sqrt();
    assert!(
        mean.abs() < 3.0 * rse / (trials as f64).sqrt(),
        "bias {mean}"
    );
    assert!((rmse / rse - 1.0).abs() < 0.15, "rmse {rmse} vs {rse}");
}
