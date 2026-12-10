//! Sampled spectrum: unbiasedness, variance and interval coverage against
//! known populations, sampled through FracMinHash with abundances.

use sqsk_fracminhash::FracMinHash;
use sqsk_hash::SplitMix64;
use sqsk_spectrum::Spectrum;

/// Population: element id -> multiplicity (geometric-like, 1..=12).
fn population(n: u64) -> Vec<u64> {
    let mut r = SplitMix64::new(5);
    (0..n)
        .map(|_| 1 + (r.next().trailing_zeros() as u64).min(11))
        .collect()
}

fn sample(pop: &[u64], scaled: u64, seed: u64) -> Spectrum {
    let mut s = FracMinHash::new(scaled, true).unwrap();
    for (id, &m) in pop.iter().enumerate() {
        let h = SplitMix64::new(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ id as u64).next();
        for _ in 0..m {
            s.add(h);
        }
    }
    Spectrum::from_fracminhash(&s).unwrap()
}

#[test]
fn exact_without_sampling() {
    let pop = population(5000);
    let s = sample(&pop, 1, 1);
    assert_eq!(s.tau(), 1.0);
    let f1 = pop.iter().filter(|&&m| m == 1).count() as f64;
    assert_eq!(s.frequency(1).value, f1);
    assert_eq!(s.frequency(1).standard_error, 0.0);
    assert_eq!(s.richness().value, 5000.0);
    assert_eq!(s.moment(1).value, pop.iter().sum::<u64>() as f64);
    let sat = 1.0 - 5000.0 / pop.iter().sum::<u64>() as f64;
    assert!((s.saturation().unwrap() - sat).abs() < 1e-12);
}

#[test]
fn estimates_are_unbiased_with_binomial_variance() {
    let pop = population(40_000);
    let scaled = 20;
    let reps = 300;
    let tau = (sqsk_fracminhash::max_hash_for_scaled(scaled) as f64 + 1.0) / 2f64.powi(64);
    let truth = |w: &dyn Fn(u64) -> f64| -> (f64, f64) {
        let t: f64 = pop.iter().map(|&m| w(m)).sum();
        let v: f64 = pop.iter().map(|&m| w(m) * w(m)).sum::<f64>() * (1.0 - tau) / tau;
        (t, v)
    };
    type Q = (
        &'static str,
        Box<dyn Fn(u64) -> f64>,
        Box<dyn Fn(&Spectrum) -> sqsk_spectrum::Est>,
    );
    let qs: Vec<Q> = vec![
        (
            "singletons",
            Box::new(|m| f64::from(u8::from(m == 1))),
            Box::new(|s| s.frequency(1)),
        ),
        (
            "doubletons",
            Box::new(|m| f64::from(u8::from(m == 2))),
            Box::new(|s| s.frequency(2)),
        ),
        ("richness", Box::new(|_| 1.0), Box::new(|s| s.richness())),
        (
            "F2",
            Box::new(|m| (m * m) as f64),
            Box::new(|s| s.moment(2)),
        ),
    ];
    let samples: Vec<Spectrum> = (0..reps).map(|i| sample(&pop, scaled, i + 100)).collect();
    for (name, w, q) in &qs {
        let (t, v) = truth(w.as_ref());
        let est: Vec<_> = samples.iter().map(q).collect();
        let mean = est.iter().map(|e| e.value).sum::<f64>() / reps as f64;
        let var = est.iter().map(|e| (e.value - mean).powi(2)).sum::<f64>() / (reps - 1) as f64;
        let mean_se2 = est.iter().map(|e| e.standard_error.powi(2)).sum::<f64>() / reps as f64;
        let cover = est
            .iter()
            .filter(|e| (e.value - t).abs() <= 1.96 * e.standard_error)
            .count();
        assert!(
            (mean - t).abs() < 4.0 * (v / reps as f64).sqrt(),
            "{name}: mean {mean} vs {t}"
        );
        assert!(
            (0.75..1.33).contains(&(var / v)),
            "{name}: variance ratio {}",
            var / v
        );
        assert!(
            (0.85..1.15).contains(&(mean_se2 / v)),
            "{name}: reported variance ratio {}",
            mean_se2 / v
        );
        assert!(
            cover as f64 / reps as f64 > 0.91,
            "{name}: coverage {cover}/{reps}"
        );
    }
}

#[test]
fn invalid_inputs() {
    assert!(Spectrum::from_fracminhash(&FracMinHash::new(10, false).unwrap()).is_err());
    assert!(Spectrum::from_sample(0.0, [1]).is_err());
    assert!(Spectrum::from_sample(1.5, [1]).is_err());
    let e = Spectrum::from_sample(0.5, []).unwrap();
    assert_eq!(e.saturation(), None);
    assert_eq!(e.richness().value, 0.0);
}
