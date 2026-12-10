//! Calibration of the reported 95 % intervals: over independent trials the
//! interval must contain the true distinct count at the nominal rate.

use sqsk_core::SketchSpec;
use sqsk_hash::SplitMix64;

/// Coverage of the 95 % interval over `trials` sketches of `n` random hashes:
/// `(coverage among reported intervals, intervals, exact estimates that are
/// wrong)`. Sketches that report an exact count give no interval.
fn coverage(spec: &str, n: usize, trials: u64) -> (f64, usize, usize) {
    let (mut hit, mut with_interval, mut exact_wrong) = (0, 0, 0);
    for t in 0..trials {
        let mut s = SketchSpec::parse(spec).unwrap().create();
        let mut g = SplitMix64::new(0x5eed ^ (t << 20) ^ n as u64);
        for _ in 0..n {
            s.add(g.next());
        }
        let e = s.estimate();
        match e.uncertainty {
            Some(u) => {
                with_interval += 1;
                assert!((u.level - 0.95).abs() < 1e-12);
                if u.lower <= n as f64 && n as f64 <= u.upper {
                    hit += 1;
                }
            }
            None => {
                if e.value != Some(n as f64) {
                    exact_wrong += 1;
                }
            }
        }
    }
    (
        hit as f64 / with_interval.max(1) as f64,
        with_interval,
        exact_wrong,
    )
}

/// Asymptotic regime (n >= 5000): coverage within 4 binomial standard errors
/// of 0.95 on both sides. Small n: the asymptotic standard errors overstate
/// the error, so intervals may only be conservative (never under-cover);
/// counts reported as exact must be exact.
#[test]
fn intervals_cover_at_nominal_rate() {
    let trials = 400u64;
    let tol = 4.0 * (0.95f64 * 0.05 / trials as f64).sqrt();
    let specs = [
        "ell",
        "hll:10",
        "ull:10",
        "hllpp:10",
        "theta:9",
        "bottomk:512",
        "ss1:512",
        "ss2:512",
    ];
    let mut failures = Vec::new();
    for spec in specs {
        for n in [10usize, 100, 1_000, 5_000, 200_000] {
            let (c, k, exact_wrong) = coverage(spec, n, trials);
            eprintln!(
                "{spec:12} n={n:7}: coverage {c:.3} ({k} intervals, {exact_wrong} wrong exact)"
            );
            let low = c < 0.95 - tol;
            let high = n >= 5_000 && c > 0.95 + tol;
            if exact_wrong > 0 || (k > 0 && (low || high)) || (n >= 5_000 && k == 0) {
                failures.push(format!(
                    "{spec} n={n}: {c:.3} ({k} intervals, {exact_wrong} wrong exact)"
                ));
            }
        }
    }
    assert!(failures.is_empty(), "miscalibrated: {failures:?}");
}
