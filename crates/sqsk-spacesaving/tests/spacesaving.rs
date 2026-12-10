//! SpaceSaving: parity with stream-lib 2.9.8 `StreamSummary` and the
//! guarantees, including after merges.

use sqsk_spacesaving::{Counter, SpaceSaving};
use sqsk_types::Mergeable;
use std::collections::HashMap;

fn fixture() -> serde_json::Value {
    let p = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/spacesaving/vectors.json"
    );
    serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap()
}

fn u(v: &serde_json::Value) -> u64 {
    v.as_str().unwrap().parse().unwrap()
}

#[test]
fn stream_lib_parity() {
    let f = fixture();
    let cases = f["cases"].as_array().unwrap();
    assert_eq!(cases.len(), 7);
    for c in cases {
        let mut s = SpaceSaving::new(c["capacity"].as_u64().unwrap() as u32).unwrap();
        for p in c["updates"].as_array().unwrap() {
            s.update(u(&p[0]), p[1].as_u64().unwrap());
        }
        let want: Vec<Counter> = c["counters"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| Counter {
                item: u(&x[0]),
                count: x[1].as_u64().unwrap(),
                error: x[2].as_u64().unwrap(),
            })
            .collect();
        assert_eq!(s.top(), want, "capacity {}", s.capacity());
        let again =
            SpaceSaving::from_parts(s.capacity(), s.total_weight(), &s.internal_order()).unwrap();
        assert_eq!(again, s);
    }
}

fn zipf_stream(seed: u64, n: usize, universe: u64) -> Vec<(u64, u64)> {
    let mut r = sqsk_hash::SplitMix64::new(seed);
    let h: f64 = (1..=universe).map(|k| 1.0 / k as f64).sum();
    (0..n)
        .map(|_| {
            let mut x = (r.next() >> 11) as f64 / (1u64 << 53) as f64 * h;
            let mut k = 1;
            while k < universe && x > 1.0 / k as f64 {
                x -= 1.0 / k as f64;
                k += 1;
            }
            (k.wrapping_mul(0x9E37_79B9_7F4A_7C15), 1 + r.next() % 3)
        })
        .collect()
}

fn check(s: &SpaceSaving, truth: &HashMap<u64, u64>) {
    let n: u64 = truth.values().sum();
    assert_eq!(s.total_weight(), n);
    for (&item, &f) in truth {
        let (lo, hi) = s.bounds(item);
        assert!(lo <= f && f <= hi, "item {item}: {lo} <= {f} <= {hi}");
        assert!(
            hi - f <= n / u64::from(s.capacity()),
            "overestimate {} > N/k",
            hi - f
        );
    }
}

#[test]
fn guarantees_hold_for_single_and_merged_sketches() {
    for (cap, universe) in [(5, 50), (32, 400), (100, 10_000)] {
        let parts: Vec<Vec<(u64, u64)>> = (0..4)
            .map(|i| zipf_stream(cap as u64 * 10 + i, 3000, universe))
            .collect();
        let mut truth = HashMap::new();
        let mut merged = SpaceSaving::new(cap).unwrap();
        for p in &parts {
            let mut s = SpaceSaving::new(cap).unwrap();
            let mut t = HashMap::new();
            for &(x, w) in p {
                s.update(x, w);
                *t.entry(x).or_insert(0) += w;
                *truth.entry(x).or_insert(0) += w;
            }
            check(&s, &t);
            merged.merge(&s).unwrap();
            check(&merged, &truth);
        }
        // Updates continue to respect the guarantees after a merge.
        for &(x, w) in &zipf_stream(99, 2000, universe) {
            merged.update(x, w);
            *truth.entry(x).or_insert(0) += w;
        }
        check(&merged, &truth);
    }
}

#[test]
fn invalid_parts_are_rejected() {
    let c = |item, count, error| Counter { item, count, error };
    assert!(SpaceSaving::from_parts(2, 10, &[c(1, 3, 0), c(2, 2, 0)]).is_err()); // order
    assert!(SpaceSaving::from_parts(2, 10, &[c(1, 3, 4)]).is_err()); // error > count
    assert!(SpaceSaving::from_parts(2, 10, &[c(1, 3, 0), c(1, 4, 0)]).is_err()); // duplicate
    assert!(SpaceSaving::from_parts(1, 10, &[c(1, 3, 0), c(2, 4, 0)]).is_err()); // capacity
    assert!(SpaceSaving::from_parts(2, 4, &[c(1, 3, 0), c(2, 4, 0)]).is_err()); // total
    assert!(SpaceSaving::new(0).is_err());
    let mut a = SpaceSaving::new(2).unwrap();
    assert!(a.merge(&SpaceSaving::new(3).unwrap()).is_err());
}

#[test]
fn merge_of_extreme_counts_saturates_without_panic() {
    let c = |item, count, error| Counter { item, count, error };
    let a = SpaceSaving::from_parts(
        2,
        u64::MAX,
        &[c(1, u64::MAX - 1, u64::MAX - 2), c(2, u64::MAX, u64::MAX)],
    )
    .unwrap();
    let b = SpaceSaving::from_parts(
        2,
        u64::MAX,
        &[c(1, u64::MAX, u64::MAX - 1), c(3, u64::MAX, u64::MAX)],
    )
    .unwrap();
    let mut m = a.clone();
    m.merge(&b).unwrap();
    assert!(m.top().iter().all(|x| x.error <= x.count));
}
