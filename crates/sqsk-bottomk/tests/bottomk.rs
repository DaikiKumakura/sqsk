//! Bottom-k invariants and accuracy.

use sqsk_bottomk::*;
use sqsk_hash::SplitMix64;
use sqsk_types::{EstimateStatus, Mergeable};

fn filled(k: usize, seed: u64, n: usize) -> (BottomK, Vec<u64>) {
    let mut g = SplitMix64::new(seed);
    let hs: Vec<u64> = (0..n).map(|_| g.next()).collect();
    let mut s = BottomK::new(k, false).unwrap();
    for &h in &hs {
        s.add(h);
    }
    (s, hs)
}

#[test]
fn keeps_k_smallest_and_merges() {
    let (s, mut hs) = filled(100, 1, 10_000);
    hs.sort_unstable();
    assert_eq!(s.hashes().collect::<Vec<_>>(), hs[..100]);
    let (a, _) = filled(100, 2, 5000);
    let (b, _) = filled(100, 3, 5000);
    let mut ab = a.clone();
    ab.merge(&b).unwrap();
    let mut all: Vec<u64> = a.hashes().chain(b.hashes()).collect();
    all.sort_unstable();
    assert_eq!(ab.hashes().collect::<Vec<_>>(), all[..100]);
    assert_eq!(a.jaccard(&a).unwrap(), Some(1.0));
    assert!(a.clone().merge(&BottomK::new(50, false).unwrap()).is_err());
    let (small, _) = filled(100, 4, 40);
    assert_eq!(small.estimate().status, EstimateStatus::Exact);
    assert!(BottomK::from_parts(2, &[1, 2, 3], None).is_err());
    assert!(BottomK::new(0, false).is_err());
}

#[test]
fn kmv_estimate_unbiased() {
    let (k, n, trials) = (256usize, 50_000usize, 300);
    let mut errs = Vec::new();
    for t in 0..trials {
        let (s, _) = filled(k, 10 + t as u64, n);
        errs.push(s.estimate().value.unwrap() / n as f64 - 1.0);
    }
    let mean = errs.iter().sum::<f64>() / trials as f64;
    let rmse = (errs.iter().map(|e| e * e).sum::<f64>() / trials as f64).sqrt();
    let rse = 1.0 / ((k - 2) as f64).sqrt();
    assert!(
        mean.abs() < 3.0 * rse / (trials as f64).sqrt(),
        "bias {mean}"
    );
    assert!((rmse / rse - 1.0).abs() < 0.15, "rmse {rmse} vs {rse}");
}
