//! SetSketch: exactness of the optimised update and merge, and statistical
//! agreement with the paper's theory (no reference implementation exists that
//! may be used; ADR-0013).

use sqsk_hash::SplitMix64;
use sqsk_setsketch::*;
use sqsk_types::Mergeable;

/// Algorithm 1 without early termination and with a fresh Fisher-Yates
/// shuffle per element, consuming the random stream the same way.
fn naive(variant: Variant, p: Params, hashes: &[u64]) -> Vec<u16> {
    let m = p.m as usize;
    let mut regs = vec![0u16; m];
    for &h in hashes {
        let mut rng = SplitMix64::new(h);
        let mut perm: Vec<usize> = (0..m).collect();
        let mut x = 0.0f64;
        for j in 1..=m {
            x = match variant {
                Variant::One => {
                    let u = ((rng.next() >> 11) + 1) as f64 / (1u64 << 53) as f64;
                    x + (-u.ln() / p.a) / (m + 1 - j) as f64
                }
                Variant::Two => {
                    let (hi, lo) = ((m - j + 1) as f64 / m as f64, (m - j) as f64 / m as f64);
                    let u = (rng.next() >> 11) as f64 / (1u64 << 53) as f64;
                    -(hi - u * (hi - lo)).ln() / p.a
                }
            };
            let kf = (1.0 - x.ln() / p.b.ln()).floor();
            let k = if kf.is_nan() {
                0
            } else {
                kf.clamp(0.0, p.q as f64 + 1.0) as u16
            };
            let r = j - 1 + ((u128::from(rng.next()) * (m - j + 1) as u128) >> 64) as usize;
            perm.swap(j - 1, r);
            let i = perm[j - 1];
            regs[i] = regs[i].max(k);
        }
    }
    regs
}

fn hashes(seed: u64, n: usize) -> Vec<u64> {
    let mut g = SplitMix64::new(seed);
    (0..n).map(|_| g.next()).collect()
}

fn sketch(variant: Variant, p: Params, hs: &[u64]) -> SetSketch {
    let mut s = SetSketch::new(variant, p).unwrap();
    for &h in hs {
        s.add(h);
    }
    s
}

#[test]
fn optimised_update_equals_naive_algorithm() {
    for variant in [Variant::One, Variant::Two] {
        for p in [
            Params::recommended(64),
            Params {
                m: 32,
                b: 2.0,
                a: 20.0,
                q: 62,
            },
            Params {
                m: 16,
                b: 1.2,
                a: 1.0,
                q: 20,
            },
        ] {
            for n in [1, 7, 300, 5000] {
                let hs = hashes(n as u64 * 31 + 1, n);
                assert_eq!(
                    sketch(variant, p, &hs).registers(),
                    naive(variant, p, &hs),
                    "{variant:?} {p:?} n={n}"
                );
            }
        }
    }
}

#[test]
fn merge_is_exact_and_order_free() {
    let p = Params::recommended(128);
    for variant in [Variant::One, Variant::Two] {
        let (a, b) = (hashes(1, 4000), hashes(2, 9000));
        let mut whole: Vec<u64> = a.iter().chain(&b).copied().collect();
        let direct = sketch(variant, p, &whole);
        whole.reverse();
        assert_eq!(sketch(variant, p, &whole), direct);
        let mut m = sketch(variant, p, &a);
        m.merge(&sketch(variant, p, &b)).unwrap();
        assert_eq!(m, direct);
        assert!(
            m.merge(&SetSketch::new(variant, Params::recommended(64)).unwrap())
                .is_err()
        );
    }
    assert!(
        SetSketch::new(
            Variant::One,
            Params {
                m: 8,
                b: 3.0,
                a: 20.0,
                q: 10
            }
        )
        .is_err()
    );
    assert!(
        SetSketch::from_registers(
            Variant::One,
            Params {
                m: 2,
                b: 2.0,
                a: 20.0,
                q: 10
            },
            &[0, 12]
        )
        .is_err()
    );
    // A base just above 1 would make the Eq. 18 series effectively endless.
    let tiny_b = f64::from_bits(1f64.to_bits() + 1000);
    let p = Params {
        m: 2,
        b: tiny_b,
        a: 20.0,
        q: 10,
    };
    assert!(SetSketch::from_registers(Variant::One, p, &[0, 1]).is_err());
}

fn stats(est: &[f64], n: f64) -> (f64, f64) {
    let t = est.len() as f64;
    let rel: Vec<f64> = est.iter().map(|e| e / n - 1.0).collect();
    (
        rel.iter().sum::<f64>() / t,
        (rel.iter().map(|e| e * e).sum::<f64>() / t).sqrt(),
    )
}

#[test]
fn cardinality_matches_theory() {
    let configs = [
        Params::recommended(256),
        Params {
            m: 256,
            b: 2.0,
            a: 20.0,
            q: 62,
        },
    ];
    for variant in [Variant::One, Variant::Two] {
        for p in configs {
            for (n, trials) in [(1usize, 300), (30, 300), (1000, 200), (30_000, 100)] {
                let est: Vec<f64> = (0..trials)
                    .map(|t| {
                        sketch(variant, p, &hashes(1_000_003 * n as u64 + t, n)).estimate_value()
                    })
                    .collect();
                let (bias, rmse) = stats(&est, n as f64);
                let rse = SetSketch::new(variant, p)
                    .unwrap()
                    .relative_standard_error();
                let tol = 4.0 * rse.max(rmse) / (trials as f64).sqrt();
                eprintln!(
                    "{variant:?} b={} n={n}: bias {bias:.4} rmse {rmse:.4} theory {rse:.4}",
                    p.b
                );
                assert!(bias.abs() < tol + 0.01, "bias {bias} (tol {tol})");
                if n >= 1000 {
                    assert!((rmse / rse - 1.0).abs() < 0.25, "rmse {rmse} vs {rse}");
                } else {
                    assert!(rmse < 1.5 * rse.max(0.0), "rmse {rmse} vs {rse}");
                }
            }
        }
    }
}

/// Fisher information for known cardinalities (Section 3.2).
fn fisher_rmse(p: Params, u: f64, v: f64, j: f64) -> f64 {
    let b = p.b;
    let pb = |x: f64| -(1.0 - x * (b - 1.0) / b).ln() / b.ln();
    let (pp, pm) = (pb(u - v * j), pb(v - u * j));
    let (bp, bm) = (b.powf(pp), b.powf(pm));
    let i = p.m as f64 * (b - 1.0).powi(2) / (b * b * b.ln().powi(2))
        * ((v * bp).powi(2) / pp
            + (u * bm).powi(2) / pm
            + (v * bp + u * bm).powi(2) / (1.0 - pp - pm));
    1.0 / i.sqrt()
}

#[test]
fn joint_jaccard_matches_fisher_information() {
    let p = Params::recommended(1024);
    for variant in [Variant::One, Variant::Two] {
        for (j_true, trials) in [(0.1f64, 60u64), (0.5, 60)] {
            // |A| = |B| = 10000 with |A ∩ B| = J |A ∪ B|.
            let n = 10_000usize;
            let inter = (2.0 * n as f64 * j_true / (1.0 + j_true)).round() as usize;
            let mut est = Vec::new();
            for t in 0..trials {
                let all = hashes(77 + t * 1000 + (j_true * 10.0) as u64, 2 * n - inter);
                let (a, b) = (&all[..n], &all[n - inter..]);
                let jt = inter as f64 / (2 * n - inter) as f64;
                let r = sketch(variant, p, a).joint(&sketch(variant, p, b)).unwrap();
                est.push(r.jaccard.unwrap() - jt);
            }
            let t = est.len() as f64;
            let bias = est.iter().sum::<f64>() / t;
            let rmse = (est.iter().map(|e| e * e).sum::<f64>() / t).sqrt();
            let theory = fisher_rmse(p, 0.5, 0.5, j_true);
            eprintln!("{variant:?} J={j_true}: bias {bias:.5} rmse {rmse:.5} fisher {theory:.5}");
            assert!(bias.abs() < 4.0 * rmse / t.sqrt() + 0.002, "bias {bias}");
            assert!(
                rmse / theory > 0.7 && rmse / theory < 1.5,
                "rmse {rmse} vs {theory}"
            );
        }
    }
}
