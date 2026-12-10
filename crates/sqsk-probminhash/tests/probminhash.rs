//! ProbMinHash: probability-Jaccard estimates against exact values,
//! scale invariance, and the portable logarithm.

use sqsk_hash::SplitMix64;
use sqsk_probminhash::{ProbMinHash, portable_ln};
use std::collections::HashMap;

fn exact_jp(a: &HashMap<u64, u64>, b: &HashMap<u64, u64>) -> f64 {
    let mut keys: Vec<u64> = a.keys().chain(b.keys()).copied().collect();
    keys.sort_unstable();
    keys.dedup();
    let w = |m: &HashMap<u64, u64>, k| m.get(&k).copied().unwrap_or(0) as f64;
    a.keys()
        .filter(|k| b.contains_key(k))
        .map(|&x| {
            let d: f64 = keys
                .iter()
                .map(|&y| (w(a, y) / w(a, x)).max(w(b, y) / w(b, x)))
                .sum();
            1.0 / d
        })
        .sum()
}

fn sketch(m: u32, weights: &HashMap<u64, u64>, salt: u64) -> ProbMinHash {
    let mut s = ProbMinHash::new(m).unwrap();
    for (&k, &w) in weights {
        for _ in 0..w {
            s.add(k ^ salt);
        }
    }
    s
}

/// Two overlapping weighted sets with different weight profiles.
fn pair(seed: u64) -> (HashMap<u64, u64>, HashMap<u64, u64>) {
    let mut r = SplitMix64::new(seed);
    let (mut a, mut b) = (HashMap::new(), HashMap::new());
    for i in 0..600u64 {
        let id = r.next();
        let wa = 1 + r.next() % 20;
        let wb = 1 + (r.next() % 20) * (i % 3);
        if i < 450 {
            a.insert(id, wa);
        }
        if i >= 150 {
            b.insert(id, wb);
        }
    }
    (a, b)
}

#[test]
fn estimates_match_exact_probability_jaccard() {
    let m = 256;
    let (a, b) = pair(1);
    let j = exact_jp(&a, &b);
    assert!(j > 0.1 && j < 0.9, "J_P = {j}");
    let reps = 300;
    // Fresh randomness per replicate: XOR every element hash with a salt.
    let est: Vec<(f64, f64)> = (0..reps)
        .map(|i| {
            let salt = SplitMix64::new(1000 + i).next();
            sketch(m, &a, salt)
                .jaccard(&sketch(m, &b, salt))
                .unwrap()
                .unwrap()
        })
        .collect();
    let mean = est.iter().map(|e| e.0).sum::<f64>() / reps as f64;
    let var = est.iter().map(|e| (e.0 - mean).powi(2)).sum::<f64>() / (reps - 1) as f64;
    let theory = j * (1.0 - j) / f64::from(m);
    assert!(
        (mean - j).abs() < 4.0 * (theory / reps as f64).sqrt(),
        "mean {mean} vs {j}"
    );
    assert!(
        (0.75..1.33).contains(&(var / theory)),
        "variance ratio {}",
        var / theory
    );
    let cover = est.iter().filter(|e| (e.0 - j).abs() <= 1.96 * e.1).count();
    assert!(cover as f64 / reps as f64 > 0.91, "coverage {cover}/{reps}");
}

#[test]
fn scale_invariant_and_deterministic() {
    let (a, _) = pair(2);
    let tripled: HashMap<u64, u64> = a.iter().map(|(&k, &w)| (k, 3 * w)).collect();
    let (s, t) = (sketch(128, &a, 0), sketch(128, &tripled, 0));
    assert_eq!(s.signature().components, t.signature().components);
    assert_eq!(s.jaccard(&t).unwrap().unwrap().0, 1.0);
    // Insertion order does not matter.
    let mut u = ProbMinHash::new(128).unwrap();
    let mut items: Vec<(u64, u64)> = a.iter().map(|(&k, &w)| (k, w)).collect();
    items.sort_unstable_by_key(|x| std::cmp::Reverse(x.0));
    for (k, w) in items {
        for _ in 0..w {
            u.add(k);
        }
    }
    assert_eq!(u, s);
}

#[test]
fn signature_roundtrip_merge_rejected_and_validation() {
    let (a, _) = pair(3);
    let s = sketch(64, &a, 0);
    let back = ProbMinHash::from_signature(64, s.signature()).unwrap();
    assert_eq!(back, s);
    assert!(back.is_sealed());
    let mut c = back.clone();
    assert!(sqsk_types::Mergeable::merge(&mut c, &s).is_err());
    let mut bad = s.signature();
    bad.components.pop();
    assert!(ProbMinHash::from_signature(64, bad).is_err());
    assert!(ProbMinHash::new(0).is_err());
    let e = ProbMinHash::new(64).unwrap();
    assert_eq!(e.jaccard(&s).unwrap(), None);
}

#[test]
fn portable_ln_is_accurate() {
    let mut r = SplitMix64::new(9);
    for _ in 0..200_000 {
        let u = ((r.next() >> 11) + 1) as f64 / (1u64 << 53) as f64;
        let x = if r.next().is_multiple_of(2) {
            u
        } else {
            1.0 / u
        };
        let (p, s) = (portable_ln(x), x.ln());
        assert!(
            (p - s).abs() <= 4.0 * f64::EPSILON * s.abs().max(1e-300),
            "{x}: {p} vs {s}"
        );
    }
    assert_eq!(portable_ln(1.0), 0.0);
    assert!((portable_ln(f64::MIN_POSITIVE / 8.0) - (f64::MIN_POSITIVE / 8.0).ln()).abs() < 1e-12);
}

/// Naive definition: for every element, generate points until every label
/// has appeared; component j keeps the element with the smallest first point
/// labelled j. The early-terminating algorithm must give the same signature.
#[test]
fn optimised_signature_equals_naive_definition() {
    let exp1 =
        |r: &mut SplitMix64| -portable_ln(((r.next() >> 11) + 1) as f64 / (1u64 << 53) as f64);
    for (m, seed) in [(1u32, 4u64), (7, 5), (64, 6)] {
        let (a, _) = pair(seed);
        let mut best = vec![(f64::INFINITY, 0u64); m as usize];
        for (&d, &w) in &a {
            let mut r = SplitMix64::new(d);
            let mut first = vec![f64::INFINITY; m as usize];
            let mut seen = 0;
            let mut x = exp1(&mut r) / w as f64;
            while seen < m {
                let j = ((u128::from(r.next()) * u128::from(m)) >> 64) as usize;
                if first[j].is_infinite() {
                    first[j] = x;
                    seen += 1;
                }
                x += exp1(&mut r) / w as f64;
            }
            for j in 0..m as usize {
                if first[j] < best[j].0 {
                    best[j] = (first[j], d);
                }
            }
        }
        let want: Vec<u64> = best.iter().map(|b| b.1).collect();
        assert_eq!(sketch(m, &a, 0).signature().components, want, "m = {m}");
    }
}
