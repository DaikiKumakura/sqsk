//! Theta sketch: Apache DataSketches parity, set algebra and accuracy.

use serde_json::Value;
use sqsk_hash::{SplitMix64, sourmash_hash};
use sqsk_theta::*;
use sqsk_types::{EstimateStatus, Mergeable};

fn fixtures() -> Value {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/theta/vectors.json"
    );
    serde_json::from_str(&std::fs::read_to_string(path).expect("fixture")).expect("json")
}

/// DataSketches item hash for an i64: MurmurHash3_x64_128 h1, seed 9001.
fn build(lg_k: u8, start: u64, n: u64) -> ThetaSketch {
    let mut s = ThetaSketch::new(lg_k).unwrap();
    for i in start..start + n {
        s.add(sourmash_hash(&(i as i64).to_le_bytes(), 9001));
    }
    s
}

fn u64s(v: &Value) -> Vec<u64> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_u64().unwrap())
        .collect()
}

fn check(s: &ThetaSketch, c: &Value, what: &str) {
    assert_eq!(s.theta(), c["theta"].as_u64().unwrap(), "theta {what}");
    assert_eq!(
        s.entries().collect::<Vec<_>>(),
        u64s(&c["entries"]),
        "entries {what}"
    );
    let want = c["estimate"].as_f64().unwrap();
    let got = s.estimate().value.unwrap();
    assert!(
        (got - want).abs() <= 1e-9 * want.max(1.0),
        "estimate {what}: {got} vs {want}"
    );
}

#[test]
fn datasketches_parity() {
    let f = fixtures();
    for c in f["cases"].as_array().unwrap() {
        let lg_k = c["lg_k"].as_u64().unwrap() as u8;
        let (start, n) = (c["start"].as_u64().unwrap(), c["n"].as_u64().unwrap());
        check(&build(lg_k, start, n), c, &format!("lg_k={lg_k} n={n}"));
    }
    for c in f["setops"].as_array().unwrap() {
        let lg_k = c["lg_k"].as_u64().unwrap() as u8;
        let ab = |k: &str| (c[k][0].as_u64().unwrap(), c[k][1].as_u64().unwrap());
        let (a, b) = (
            build(lg_k, ab("a").0, ab("a").1),
            build(lg_k, ab("b").0, ab("b").1),
        );
        let r = match c["op"].as_str().unwrap() {
            "union" => {
                ThetaSketch::union(c["union_lg_k"].as_u64().unwrap() as u8, &[&a, &b]).unwrap()
            }
            "intersection" => a.intersection(&b),
            "a_not_b" => a.a_not_b(&b),
            o => panic!("{o}"),
        };
        check(
            &r,
            c,
            &format!("{} {c}", c["op"])
                .chars()
                .take(80)
                .collect::<String>(),
        );
    }
}

#[test]
fn exact_mode_and_validation() {
    let s = build(10, 0, 500);
    assert_eq!(s.estimate().status, EstimateStatus::Exact);
    assert_eq!(s.estimate().value, Some(500.0));
    assert_eq!(
        ThetaSketch::new(10).unwrap().estimate().status,
        EstimateStatus::Empty
    );
    assert!(ThetaSketch::new(4).is_err());
    assert!(ThetaSketch::from_parts(5, MAX_THETA, &[2, 1]).is_err());
    assert!(ThetaSketch::from_parts(5, 10, &[10]).is_err());
    assert!(ThetaSketch::from_parts(5, 10, &[0]).is_err());
    let big = build(5, 0, 10_000);
    let e: Vec<u64> = big.entries().collect();
    assert_eq!(ThetaSketch::from_parts(5, big.theta(), &e).unwrap(), big);
}

#[test]
fn merge_is_union() {
    let mut a = build(8, 0, 30_000);
    let b = build(8, 20_000, 30_000);
    a.merge(&b).unwrap();
    let whole = build(8, 0, 50_000);
    let rel = a.estimate().value.unwrap() / whole.estimate().value.unwrap() - 1.0;
    assert!(rel.abs() < 0.15, "{rel}");
}

#[test]
fn statistical_accuracy() {
    // KMV: RSE about 1/sqrt(k - 1) in estimation mode (ADR-0005 tolerances).
    let lg_k = 9u8;
    let k = 512.0f64;
    let n = 100_000usize;
    let trials = 300;
    let mut errs = Vec::new();
    let mut cover = 0;
    for t in 0..trials {
        let mut g = SplitMix64::new(77 + t as u64);
        let mut s = ThetaSketch::new(lg_k).unwrap();
        for _ in 0..n {
            s.add(g.next());
        }
        let e = s.estimate();
        let u = e.uncertainty.unwrap();
        cover += usize::from(u.lower <= n as f64 && n as f64 <= u.upper);
        errs.push(e.value.unwrap() / n as f64 - 1.0);
    }
    let mean = errs.iter().sum::<f64>() / trials as f64;
    let rmse = (errs.iter().map(|e| e * e).sum::<f64>() / trials as f64).sqrt();
    // Retained count varies between k and 15/16 * 2k, so the RSE lies between
    // 1/sqrt(1.875 k) and 1/sqrt(k).
    let (lo, hi) = (1.0 / (1.875 * k).sqrt(), 1.0 / (k - 1.0).sqrt());
    assert!(
        mean.abs() < 3.0 * hi / (trials as f64).sqrt(),
        "bias {mean}"
    );
    assert!(
        rmse > 0.85 * lo && rmse < 1.15 * hi,
        "rmse {rmse} not in [{lo}, {hi}]"
    );
    let rate = cover as f64 / trials as f64;
    assert!((0.91..=0.99).contains(&rate), "coverage {rate}");
}
