//! HyperLogLog: hash4j parity, invariants and accuracy.

use proptest::prelude::*;
use serde_json::Value;
use sqsk_hash::SplitMix64;
use sqsk_hyperloglog::*;
use sqsk_types::{EstimateStatus, Mergeable};

fn fixtures() -> Value {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/hyperloglog/vectors.json"
    );
    serde_json::from_str(&std::fs::read_to_string(path).expect("fixture")).expect("json")
}

fn unhex(s: &str) -> Vec<u8> {
    (0..s.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&s[i..i + 2], 16).unwrap())
        .collect()
}

fn build(p: u8, seed: u64, n: usize) -> HyperLogLog {
    let mut g = SplitMix64::new(seed);
    let mut s = HyperLogLog::new(p).unwrap();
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

fn close(a: Option<f64>, reference: &Value, rel: f64) -> bool {
    match reference.as_f64() {
        Some(r) => a.is_some_and(|a| (a - r).abs() <= rel * r.max(1.0)),
        None => a.is_none(),
    }
}

#[test]
fn hash4j_parity() {
    let f = fixtures();
    let cases = f["cases"].as_array().unwrap();
    assert_eq!(cases.len(), 35);
    for c in cases {
        let p = c["p"].as_u64().unwrap() as u8;
        let seed: u64 = c["seed"].as_str().unwrap().parse().unwrap();
        let n = c["n"].as_u64().unwrap() as usize;
        let s = build(p, seed, n);
        let state = unhex(c["state"].as_str().unwrap());
        assert_eq!(s.to_packed_bytes(), state, "state p={p} n={n}");
        assert_eq!(HyperLogLog::from_packed_bytes(p, &state).unwrap(), s);
        // hash4j's CORRECTED_RAW estimator is a different (further corrected)
        // estimator than Ertl's improved raw estimator, so only the ML
        // estimates are compared; see DECISIONS.md ADR-0010.
        let ml = s.estimate_ml().value;
        assert!(
            close(ml, &c["ml"], 1e-7),
            "ml p={p} n={n}: {ml:?} vs {}",
            c["ml"]
        );
    }
    for r in f["downsize"].as_array().unwrap() {
        let p = r["p"].as_u64().unwrap() as u8;
        let p2 = r["p2"].as_u64().unwrap() as u8;
        let a = build(p, 42, 50000);
        assert_eq!(
            a.reduce(p2).unwrap().to_packed_bytes(),
            unhex(r["state"].as_str().unwrap()),
            "downsize {p}->{p2}"
        );
    }
}

#[test]
fn reduce_equals_direct() {
    let mut g = SplitMix64::new(1);
    let hashes: Vec<u64> = (0..30000).map(|_| g.next() >> (g.next() % 50)).collect();
    for p2 in [3u8, 7, 10, 12] {
        let mut a = HyperLogLog::new(12).unwrap();
        let mut b = HyperLogLog::new(p2).unwrap();
        for &h in &hashes {
            a.add(h);
            b.add(h);
        }
        assert_eq!(a.reduce(p2).unwrap(), b, "p2={p2}");
    }
}

#[test]
fn empty() {
    let s = HyperLogLog::new(10).unwrap();
    assert_eq!(s.estimate_ml().status, EstimateStatus::Empty);
    assert_eq!(s.estimate_improved_raw().value, Some(0.0));
    assert!(HyperLogLog::new(2).is_err());
    assert!(HyperLogLog::from_registers(4, vec![62; 16]).is_err());
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(64))]
    #[test]
    fn merge_laws(xs in proptest::collection::vec(any::<u64>(), 0..2000),
                  ys in proptest::collection::vec(any::<u64>(), 0..2000)) {
        let mk = |v: &[u64]| { let mut s = HyperLogLog::new(8).unwrap(); for &h in v { s.add(h); } s };
        let (a, b) = (mk(&xs), mk(&ys));
        let mut ab = a.clone(); ab.merge(&b).unwrap();
        let mut ba = b.clone(); ba.merge(&a).unwrap();
        prop_assert_eq!(&ab, &ba);
        let mut aa = a.clone(); aa.merge(&a).unwrap();
        prop_assert_eq!(&aa, &a);
        let union: Vec<u64> = xs.iter().chain(&ys).copied().collect();
        prop_assert_eq!(mk(&union), ab);
    }
}

#[test]
fn statistical_accuracy() {
    // m = 1024, asymptotic RSE about 3.25 %; 400 streamed trials per n.
    for &n in &[100usize, 5_000, 200_000] {
        let mut errs_raw = Vec::new();
        let mut errs_ml = Vec::new();
        let mut covered = 0;
        let mut rse = 0.0;
        for trial in 0..400u64 {
            let mut s = HyperLogLog::new(10).unwrap();
            let mut g = SplitMix64::new(trial * 1_000_003 + n as u64);
            for _ in 0..n {
                s.add(g.next());
            }
            rse = s.theoretical_rse();
            errs_raw.push(s.estimate_improved_raw().value.unwrap() / n as f64 - 1.0);
            let e = s.estimate_ml();
            let u = e.uncertainty.unwrap();
            if u.lower <= n as f64 && n as f64 <= u.upper {
                covered += 1;
            }
            errs_ml.push(e.value.unwrap() / n as f64 - 1.0);
        }
        for errs in [&errs_raw, &errs_ml] {
            let mean = errs.iter().sum::<f64>() / 400.0;
            let rmse = (errs.iter().map(|e| e * e).sum::<f64>() / 400.0).sqrt();
            assert!(mean.abs() < 3.0 * rmse / 20.0, "n={n} bias {mean}");
            assert!(rmse <= rse * 1.15, "n={n} rmse {rmse} theory {rse}");
            if n >= 200_000 {
                assert!(rmse >= rse * 0.85, "n={n} rmse {rmse} theory {rse}");
            }
        }
        assert!(covered as f64 / 400.0 >= 0.915, "n={n} coverage {covered}");
    }
}
