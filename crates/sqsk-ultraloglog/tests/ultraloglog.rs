//! UltraLogLog: hash4j parity, invariants and accuracy.

use serde_json::Value;
use sqsk_hash::SplitMix64;
use sqsk_types::{EstimateStatus, Mergeable};
use sqsk_ultraloglog::*;

fn fixtures() -> Value {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/ultraloglog/vectors.json"
    );
    serde_json::from_str(&std::fs::read_to_string(path).expect("fixture")).expect("json")
}

fn unhex(s: &str) -> Vec<u8> {
    (0..s.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&s[i..i + 2], 16).unwrap())
        .collect()
}

/// Same hash stream as the Java harness (one in eight hashes skewed).
fn build(p: u8, seed: u64, n: usize) -> UltraLogLog {
    let mut g = SplitMix64::new(seed);
    let mut s = UltraLogLog::new(p).unwrap();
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
    assert_eq!(cases.len(), 42);
    for c in cases {
        let p = c["p"].as_u64().unwrap() as u8;
        let seed: u64 = c["seed"].as_str().unwrap().parse().unwrap();
        let n = c["n"].as_u64().unwrap() as usize;
        let s = build(p, seed, n);
        let state = unhex(c["state"].as_str().unwrap());
        assert_eq!(s.registers(), &state[..], "state p={p} n={n}");
        assert_eq!(UltraLogLog::from_registers(p, &state).unwrap(), s);
        let fg = s.estimate_fgra();
        assert!(
            close(fg.value, &c["fgra"], 1e-12),
            "fgra p={p} n={n}: {:?} vs {}",
            fg.value,
            c["fgra"]
        );
        let ml = s.estimate_ml();
        if c["ml"].as_str() == Some("inf") {
            assert_eq!(ml.status, EstimateStatus::Saturated, "p={p} n={n}");
        } else {
            assert!(
                close(ml.value, &c["ml"], 1e-7),
                "ml p={p} n={n}: {:?} vs {}",
                ml.value,
                c["ml"]
            );
        }
    }
    for d in f["downsize"].as_array().unwrap() {
        let p = d["p"].as_u64().unwrap() as u8;
        let p2 = d["p2"].as_u64().unwrap() as u8;
        let r = build(p, 42, 50000).reduce(p2).unwrap();
        assert_eq!(
            r.registers(),
            &unhex(d["state"].as_str().unwrap())[..],
            "downsize {p}->{p2}"
        );
    }
}

#[test]
fn merge_and_reduce_laws() {
    let a = build(10, 1, 5000);
    let b = build(10, 2, 7000);
    let mut ab = a.clone();
    ab.merge(&b).unwrap();
    let mut ba = b.clone();
    ba.merge(&a).unwrap();
    assert_eq!(ab, ba);
    let mut aa = a.clone();
    aa.merge(&a).unwrap();
    assert_eq!(aa, a);
    // Union of streams equals the merged sketch.
    let mut g1 = SplitMix64::new(5);
    let mut whole = UltraLogLog::new(10).unwrap();
    let mut x = UltraLogLog::new(10).unwrap();
    let mut y = UltraLogLog::new(12).unwrap();
    for i in 0..20000 {
        let h = g1.next();
        whole.add(h);
        if i % 2 == 0 { x.add(h) } else { y.add(h) }
    }
    x.merge(&y).unwrap();
    assert_eq!(x, whole);
    assert_eq!(build(12, 9, 30000).reduce(8).unwrap(), {
        let mut g = SplitMix64::new(9);
        let mut s = UltraLogLog::new(8).unwrap();
        for _ in 0..30000 {
            let h = g.next();
            let r = g.next();
            s.add(if r.is_multiple_of(8) {
                h >> ((r >> 3) % 64)
            } else {
                h
            });
        }
        s
    });
}

#[test]
fn invalid_states_rejected() {
    assert!(UltraLogLog::new(2).is_err());
    assert!(UltraLogLog::new(27).is_err());
    assert!(UltraLogLog::from_registers(8, &[0u8; 255]).is_err());
    let mut regs = vec![0u8; 256];
    regs[0] = 1; // u below the first possible update value
    assert!(UltraLogLog::from_registers(8, &regs).is_err());
}

#[test]
fn statistical_accuracy() {
    // Asymptotic regime, p = 8: bias < 3 SE and RMSE within 15 % of theory (ADR-0005).
    let p = 8u8;
    let m = 256.0f64;
    let n = 200_000usize;
    let trials = 300;
    let mut errs_ml = Vec::new();
    let mut errs_fg = Vec::new();
    for t in 0..trials {
        let mut g = SplitMix64::new(1000 + t as u64);
        let mut s = UltraLogLog::new(p).unwrap();
        for _ in 0..n {
            s.add(g.next());
        }
        errs_ml.push(s.estimate_ml().value.unwrap() / n as f64 - 1.0);
        errs_fg.push(s.estimate_fgra().value.unwrap() / n as f64 - 1.0);
    }
    for (errs, rse) in [
        (&errs_ml, 0.760_862_1 / m.sqrt()),
        (&errs_fg, (0.611_893_1 / m).sqrt()),
    ] {
        let mean = errs.iter().sum::<f64>() / trials as f64;
        let rmse = (errs.iter().map(|e| e * e).sum::<f64>() / trials as f64).sqrt();
        assert!(
            mean.abs() < 3.0 * rse / (trials as f64).sqrt(),
            "bias {mean}"
        );
        assert!((rmse / rse - 1.0).abs() < 0.15, "rmse {rmse} vs {rse}");
    }
}
