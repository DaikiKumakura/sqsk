//! Calibration of the reported 95 % intervals: over independent trials the
//! interval must contain the true distinct count at the nominal rate.

use sqsk_core::SketchSpec;
use sqsk_hash::SplitMix64;

/// Coverage of the 95 % interval over `trials` sketches of `n` random hashes.
fn coverage(spec: &str, n: usize, trials: u64) -> (f64, usize) {
    let mut hit = 0;
    let mut with_interval = 0;
    for t in 0..trials {
        let mut s = SketchSpec::parse(spec).unwrap().create();
        let mut g = SplitMix64::new(0x5eed ^ (t << 20) ^ n as u64);
        for _ in 0..n {
            s.add(g.next());
        }
        let e = s.estimate();
        if let Some(u) = e.uncertainty {
            with_interval += 1;
            assert!((u.level - 0.95).abs() < 1e-12);
            if u.lower <= n as f64 && n as f64 <= u.upper {
                hit += 1;
            }
        }
    }
    (hit as f64 / with_interval.max(1) as f64, with_interval)
}

#[test]
fn intervals_cover_at_nominal_rate() {
    let trials = 400u64;
    // Binomial tolerance: 4 standard errors of a 95 % proportion.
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
        for n in [5_000usize, 200_000] {
            let (c, k) = coverage(spec, n, trials);
            eprintln!("{spec:10} n={n:7}: coverage {c:.3} ({k} intervals)");
            if k == 0 || (c - 0.95).abs() > tol {
                failures.push(format!("{spec} n={n}: {c:.3}"));
            }
        }
    }
    assert!(failures.is_empty(), "miscalibrated: {failures:?}");
}
