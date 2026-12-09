//! ExaLogLog correctness tests: published constants, invariants and accuracy.

use proptest::prelude::*;
use sqsk_exaloglog::*;
use sqsk_hash::SplitMix64;
use sqsk_types::{Cardinality, EstimateStatus, Mergeable};

fn cfg(t: u8, d: u8, p: u8) -> ExaLogLogConfig {
    ExaLogLogConfig::new(t, d, p).unwrap()
}

fn fill(s: &mut ExaLogLog, seed: u64, n: usize) {
    let mut g = SplitMix64::new(seed);
    for _ in 0..n {
        s.add(g.next());
    }
}

#[test]
fn published_mvp_values() {
    // Paper section 2.5: ELL(2,20) 3.67, ELL(2,24) 3.78, ELL(1,9) 3.90.
    assert!((mvp_ml(2, 20) - 3.67).abs() < 0.005, "{}", mvp_ml(2, 20));
    assert!((mvp_ml(2, 24) - 3.78).abs() < 0.005, "{}", mvp_ml(2, 24));
    assert!((mvp_ml(1, 9) - 3.90).abs() < 0.005, "{}", mvp_ml(1, 9));
}

#[test]
fn default_config_rse() {
    let c = ExaLogLogConfig::default_dense();
    let rse = theoretical_rse(&c);
    assert!((rse - 0.0080).abs() < 0.0001, "{rse}");
}

#[test]
fn alpha_identity_matches_brute_force() {
    // alpha(u) = sum_{k > u} rho(k) with rho(k) = 2^-phi(k) (eq. 11), checked
    // through the ML coefficients of single-register sketches.
    for &(t, d, p) in &[
        (0u8, 0u8, 2u8),
        (1, 9, 4),
        (2, 20, 6),
        (2, 24, 2),
        (3, 10, 3),
    ] {
        let c = cfg(t, d, p);
        let maxk = c.max_update_value();
        for u in [0u64, 1, 2, 3, 5, 17, maxk / 2, maxk - 1, maxk] {
            let mut brute: u128 = 0;
            for k in (u + 1)..=maxk {
                let v = u64::from(t) + 1 + ((k - 1) >> t);
                let phi = v.min(64 - u64::from(p)) as u32;
                brute += 1u128 << (64 - u32::from(p) - phi);
            }
            // Build m registers with max value u and all history bits set,
            // so only alpha(u) contributes to alpha.
            let reg = if u == 0 {
                0
            } else {
                (u << d) | ((1u64 << d) - 1)
            };
            let regs = vec![reg; c.register_count()];
            if u > 0 && u <= u64::from(d) {
                continue; // such a register is not reachable; skip
            }
            let co = MlCoefficients::from_registers(&c, &regs);
            assert_eq!(
                co.alpha_scaled,
                brute * c.register_count() as u128,
                "t={t} d={d} p={p} u={u}"
            );
        }
    }
}

#[test]
fn empty_and_tiny() {
    let s = ExaLogLog::new(ExaLogLogConfig::default_dense());
    let e = s.estimate_cardinality();
    assert_eq!(e.status, EstimateStatus::Empty);
    assert_eq!(e.value, Some(0.0));
    let mut s = ExaLogLog::new(ExaLogLogConfig::default_dense());
    s.add(0x1234_5678_9abc_def0);
    let v = s.estimate_cardinality().value.unwrap();
    assert!((v - 1.0).abs() < 0.05, "{v}");
}

#[test]
fn sparse_and_dense_agree() {
    for n in [0usize, 1, 10, 100, 1000, 3000, 20000] {
        let mut a = ExaLogLog::new(ExaLogLogConfig::default_dense());
        let mut b = ExaLogLog::new_dense(ExaLogLogConfig::default_dense());
        fill(&mut a, 7, n);
        fill(&mut b, 7, n);
        assert_eq!(a.registers(), b.registers(), "n={n}");
    }
}

#[test]
fn token_roundtrip_preserves_insertion() {
    // p + t = 26 = v is the tightest configuration the tokens must support.
    let c = cfg(2, 20, 24);
    let mut a = ExaLogLog::new_dense(c);
    let mut b = ExaLogLog::new_dense(c);
    let mut g = SplitMix64::new(3);
    for _ in 0..200_000 {
        let h = g.next() >> (g.next() % 64);
        a.add(h);
        b.add(token_to_hash(hash_to_token(h)));
    }
    assert!(a.registers() == b.registers());
}

#[test]
fn packed_roundtrip_all_widths() {
    for &(t, d, p) in &[
        (2u8, 20u8, 8u8),
        (2, 24, 11),
        (1, 9, 5),
        (0, 0, 4),
        (2, 56, 3),
        (0, 58, 2),
    ] {
        let c = cfg(t, d, p);
        let mut s = ExaLogLog::new_dense(c);
        fill(&mut s, 11, 5000);
        let bytes = s.to_packed_bytes();
        assert_eq!(bytes.len(), c.packed_len());
        let r = ExaLogLog::from_packed_bytes(c, &bytes).unwrap();
        assert_eq!(r.registers(), s.registers());
    }
}

#[test]
fn corrupted_state_rejected() {
    let c = cfg(2, 20, 4);
    let mut s = ExaLogLog::new_dense(c);
    fill(&mut s, 1, 100);
    let mut regs = s.registers();
    regs[0] = (c.max_update_value() + 1) << 20;
    assert!(ExaLogLog::from_registers(c, regs).is_err());
    let mut regs = s.registers();
    regs[1] = 1; // history bit without maximum
    assert!(ExaLogLog::from_registers(c, regs).is_err());
    assert!(ExaLogLog::from_packed_bytes(c, &[0u8; 3]).is_err());
}

#[test]
fn reduction_equals_direct_sketching() {
    let big = cfg(2, 24, 12);
    for &(d2, p2) in &[(24u8, 12u8), (20, 12), (24, 8), (16, 6), (0, 2), (24, 2)] {
        let small = cfg(2, d2, p2);
        let mut a = ExaLogLog::new_dense(big);
        let mut b = ExaLogLog::new_dense(small);
        let mut g = SplitMix64::new(99);
        for _ in 0..50000 {
            let h = g.next() >> (g.next() % 40);
            a.add(h);
            b.add(h);
        }
        assert_eq!(
            a.reduce(d2, p2).unwrap().registers(),
            b.registers(),
            "d'={d2} p'={p2}"
        );
    }
}

#[test]
fn merge_with_different_parameters() {
    let mut a = ExaLogLog::new_dense(cfg(2, 24, 12));
    let mut b = ExaLogLog::new_dense(cfg(2, 20, 10));
    let mut direct = ExaLogLog::new_dense(cfg(2, 20, 10));
    let mut g = SplitMix64::new(5);
    for i in 0..40000 {
        let h = g.next();
        if i % 2 == 0 {
            a.add(h)
        } else {
            b.add(h)
        }
        direct.add(h);
    }
    a.merge(&b).unwrap();
    assert_eq!(a.config(), cfg(2, 20, 10));
    assert_eq!(a.registers(), direct.registers());
    let mut c = ExaLogLog::new(cfg(1, 9, 10));
    assert!(c.merge(&b).is_err());
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(64))]
    #[test]
    fn merge_laws(xs in proptest::collection::vec(any::<u64>(), 0..3000),
                  ys in proptest::collection::vec(any::<u64>(), 0..3000),
                  zs in proptest::collection::vec(any::<u64>(), 0..300)) {
        let c = cfg(2, 20, 6);
        let mk = |v: &[u64]| { let mut s = ExaLogLog::new(c); for &h in v { s.add(h); } s };
        let (a, b, cc) = (mk(&xs), mk(&ys), mk(&zs));
        // idempotent
        let mut aa = a.clone(); aa.merge(&a).unwrap();
        prop_assert_eq!(aa.registers(), a.registers());
        // commutative
        let mut ab = a.clone(); ab.merge(&b).unwrap();
        let mut ba = b.clone(); ba.merge(&a).unwrap();
        prop_assert_eq!(ab.registers(), ba.registers());
        // associative
        let mut ab_c = ab.clone(); ab_c.merge(&cc).unwrap();
        let mut bc = b.clone(); bc.merge(&cc).unwrap();
        let mut a_bc = a.clone(); a_bc.merge(&bc).unwrap();
        prop_assert_eq!(ab_c.registers(), a_bc.registers());
        // union homomorphism
        let union: Vec<u64> = xs.iter().chain(&ys).copied().collect();
        prop_assert_eq!(mk(&union).registers(), ab.registers());
        // registers always valid
        prop_assert!(ExaLogLog::from_registers(c, ab.registers()).is_ok());
    }
}

struct Sim {
    mean: f64,
    rmse: f64,
    coverage: f64,
}

fn simulate(c: ExaLogLogConfig, n: usize, trials: usize) -> Sim {
    let mut errs = Vec::with_capacity(trials);
    let mut covered = 0usize;
    for trial in 0..trials {
        let mut s = ExaLogLog::new_dense(c);
        fill(&mut s, 1_000_003 * trial as u64 + n as u64, n);
        let e = s.estimate_ml(true);
        let u = e.uncertainty.unwrap();
        if u.lower <= n as f64 && n as f64 <= u.upper {
            covered += 1;
        }
        errs.push(e.value.unwrap() / n as f64 - 1.0);
    }
    let mean = errs.iter().sum::<f64>() / trials as f64;
    let rmse = (errs.iter().map(|e| e * e).sum::<f64>() / trials as f64).sqrt();
    Sim {
        mean,
        rmse,
        coverage: covered as f64 / trials as f64,
    }
}

/// Accuracy simulation with pre-registered tolerances (ADR-0005), streamed
/// trials. Asymptotic regime (n/m >= 200): bias within 3 standard errors,
/// empirical RSE within 15 % of theory, 95 % interval coverage inside the
/// binomial(400, 0.95) 99.9 % band.
#[test]
fn statistical_accuracy_ml_asymptotic() {
    let c = cfg(2, 20, 8);
    let rse = theoretical_rse(&c);
    for &n in &[51_200usize, 200_000, 1_000_000] {
        let s = simulate(c, n, 400);
        assert!(s.mean.abs() < 3.0 * s.rmse / 20.0, "n={n} bias {}", s.mean);
        assert!(
            (s.rmse / rse - 1.0).abs() < 0.15,
            "n={n} rmse {} theory {rse}",
            s.rmse
        );
        assert!(
            (0.915..=0.985).contains(&s.coverage),
            "n={n} coverage {}",
            s.coverage
        );
    }
}

/// Pre-asymptotic regime: the estimator stays unbiased and the asymptotic
/// interval is conservative (error not larger than theory, coverage >= 0.915).
#[test]
fn statistical_accuracy_ml_small_n() {
    let c = cfg(2, 20, 8);
    let rse = theoretical_rse(&c);
    for &n in &[10usize, 100, 1000, 5000] {
        let s = simulate(c, n, 400);
        assert!(
            s.mean.abs() < 3.0 * s.rmse / 20.0 + 1e-12,
            "n={n} bias {}",
            s.mean
        );
        assert!(s.rmse <= rse * 1.15, "n={n} rmse {} theory {rse}", s.rmse);
        assert!(s.coverage >= 0.915, "n={n} coverage {}", s.coverage);
    }
}

#[test]
fn martingale_accuracy_and_consistency() {
    let c = cfg(2, 16, 8);
    let trials = 300usize;
    let n = 50000usize;
    let mut errs = Vec::new();
    let mut m = MartingaleExaLogLog::new(c);
    let rse = m.theoretical_rse();
    for trial in 0..trials {
        m = MartingaleExaLogLog::new(c);
        let mut g = SplitMix64::new(trial as u64 * 7919 + 1);
        for _ in 0..n {
            m.add(g.next());
        }
        errs.push(m.estimate_cardinality().value.unwrap() / n as f64 - 1.0);
        // state change probability equals the sum of register probabilities
        let p = m.state_change_probability();
        assert!(p > 0.0 && p < 1.0);
    }
    let mean = errs.iter().sum::<f64>() / trials as f64;
    let rmse = (errs.iter().map(|e| e * e).sum::<f64>() / trials as f64).sqrt();
    assert!(
        mean.abs() < 3.0 * rmse / (trials as f64).sqrt(),
        "bias {mean}"
    );
    assert!((rmse / rse - 1.0).abs() < 0.2, "rmse {rmse} theory {rse}");
    // the martingale's sketch is an ordinary ExaLogLog state
    assert!(m.sketch().estimate_ml(true).value.unwrap() > 0.0);
}

#[test]
fn sparse_estimate_equals_dense_estimate() {
    let cfg = ExaLogLogConfig::new(2, 20, 11).unwrap();
    let mut g = sqsk_hash::SplitMix64::new(77);
    for n in [0usize, 1, 5, 50, 300] {
        let mut sp = ExaLogLog::new(cfg);
        let mut de = ExaLogLog::new_dense(cfg);
        for _ in 0..n {
            let h = g.next();
            sp.add(h);
            de.add(h);
        }
        assert!(sp.is_sparse() || n == 0 || !ExaLogLog::is_sparse_size(&cfg, n));
        assert_eq!(
            sp.estimate_ml(true).value,
            de.estimate_ml(true).value,
            "n={n}"
        );
    }
}
