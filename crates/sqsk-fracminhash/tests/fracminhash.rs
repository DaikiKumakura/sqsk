//! FracMinHash invariants and sampling accuracy.

use sqsk_fracminhash::*;
use sqsk_hash::SplitMix64;
use sqsk_types::{EstimateStatus, Mergeable};

fn filled(scaled: u64, seed: u64, n: usize, abund: bool) -> (FracMinHash, Vec<u64>) {
    let mut g = SplitMix64::new(seed);
    let mut s = FracMinHash::new(scaled, abund).unwrap();
    let hs: Vec<u64> = (0..n).map(|_| g.next()).collect();
    for &h in &hs {
        s.add(h);
    }
    (s, hs)
}

#[test]
fn sampling_rule_and_downsample() {
    let (s, hs) = filled(10, 1, 50_000, false);
    let want: Vec<u64> = {
        let mut v: Vec<u64> = hs.iter().copied().filter(|&h| h <= s.max_hash()).collect();
        v.sort_unstable();
        v.dedup();
        v
    };
    assert_eq!(s.hashes().collect::<Vec<_>>(), want);
    let d = s.downsample(100).unwrap();
    let (direct, _) = filled(100, 1, 50_000, false);
    assert_eq!(d, direct);
    assert!(s.downsample(5).is_err());
    assert!(FracMinHash::new(0, false).is_err());
}

#[test]
fn merge_union_abundance_and_similarity() {
    let (mut a, _) = filled(1, 2, 1000, true);
    let b = a.clone();
    a.merge(&b).unwrap();
    assert!(a.hashes_with_abundance().all(|(_, n)| n == 2));
    let (x, _) = filled(5, 3, 20_000, false);
    let (y, _) = filled(10, 3, 20_000, false);
    // Same stream at different scaled: similarity on the common scale is 1.
    assert_eq!(x.jaccard(&y).unwrap(), Some(1.0));
    assert_eq!(x.containment_in(&y).unwrap(), Some(1.0));
    let (z, _) = filled(10, 4, 20_000, false);
    assert_eq!(x.intersection_size(&z).unwrap(), 0);
    let mut ab = FracMinHash::new(10, true).unwrap();
    assert!(ab.merge(&z).is_err());
    let e = FracMinHash::new(10, false).unwrap();
    assert_eq!(e.jaccard(&e).unwrap(), None);
    assert_eq!(e.estimate().status, EstimateStatus::BelowDetectionLimit);
}

#[test]
fn from_parts_validation() {
    assert!(FracMinHash::from_parts(10, &[3, 2], None).is_err());
    assert!(FracMinHash::from_parts(10, &[u64::MAX], None).is_err());
    assert!(FracMinHash::from_parts(10, &[1, 2], Some(&[1])).is_err());
    assert!(FracMinHash::from_parts(10, &[1, 2], Some(&[1, 0])).is_err());
    assert!(FracMinHash::from_parts(10, &[1, 2], Some(&[1, 3])).is_ok());
}

#[test]
fn estimate_unbiased_and_interval_covers() {
    let n = 100_000usize;
    let trials = 400;
    let mut cover = 0;
    let mut errs = Vec::new();
    for t in 0..trials {
        let (s, _) = filled(100, 100 + t, n, false);
        let e = s.estimate();
        let u = e.uncertainty.unwrap();
        cover += usize::from(u.lower <= n as f64 && n as f64 <= u.upper);
        errs.push(e.value.unwrap() / n as f64 - 1.0);
    }
    let mean = errs.iter().sum::<f64>() / trials as f64;
    let rse = (1.0f64 / 1000.0).sqrt();
    assert!(
        mean.abs() < 3.0 * rse / (trials as f64).sqrt(),
        "bias {mean}"
    );
    let rate = cover as f64 / trials as f64;
    // Binomial 99.9 % band around 0.95 for 400 trials.
    assert!((0.915..=0.985).contains(&rate), "coverage {rate}");
}
