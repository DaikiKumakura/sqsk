//! Sampled frequency spectrum (MEMO section 16.2).
//!
//! The sample is a FracMinHash with abundances: every distinct element whose
//! hash is at most `max_hash` is kept with its exact multiplicity, so each
//! element is retained independently with probability
//! `tau = (max_hash + 1) / 2^64` (fixed threshold, not adaptive).
//!
//! With `f_r` the number of distinct elements seen exactly `r` times in the
//! sample, `f_r / tau` estimates the population count `F_r` without bias.
//! Its variance is `F_r (1 - tau) / tau`, estimated by
//! `f_r (1 - tau) / tau^2`; sums over elements (richness, moments) follow the
//! same Horvitz–Thompson form. Ratios (abundance distribution, saturation,
//! coverage) are ratio estimators and carry no standard error here.

#![forbid(unsafe_code)]

use sqsk_fracminhash::FracMinHash;
use sqsk_types::SketchError;
use std::collections::BTreeMap;

/// An estimate with its standard error.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Est {
    /// Estimated value.
    pub value: f64,
    /// Standard error.
    pub standard_error: f64,
}

/// Frequency spectrum of a fixed-threshold sample.
#[derive(Debug, Clone, PartialEq)]
pub struct Spectrum {
    tau: f64,
    /// multiplicity r -> number of sampled distinct elements with it
    sample: BTreeMap<u64, u64>,
}

impl Spectrum {
    /// Spectrum of a FracMinHash that tracks abundances.
    pub fn from_fracminhash(s: &FracMinHash) -> Result<Self, SketchError> {
        if !s.track_abundance() {
            return Err(SketchError::InvalidParameter(
                "the frequency spectrum needs a FracMinHash with abundances (fmh-abund)".into(),
            ));
        }
        let tau = (s.max_hash() as f64 + 1.0) / 18_446_744_073_709_551_616.0;
        Self::from_sample(tau, s.hashes_with_abundance().map(|(_, n)| n))
    }

    /// Spectrum from the multiplicities of the sampled distinct elements
    /// (zeros are ignored) and the sampling probability `tau` in (0, 1].
    pub fn from_sample(
        tau: f64,
        multiplicities: impl IntoIterator<Item = u64>,
    ) -> Result<Self, SketchError> {
        if !(tau > 0.0 && tau <= 1.0) {
            return Err(SketchError::InvalidParameter(format!(
                "sampling probability {tau} outside (0, 1]"
            )));
        }
        let mut sample = BTreeMap::new();
        for r in multiplicities.into_iter().filter(|&r| r > 0) {
            *sample.entry(r).or_insert(0) += 1;
        }
        Ok(Self { tau, sample })
    }

    /// Sampling probability.
    pub fn tau(&self) -> f64 {
        self.tau
    }

    /// Observed frequency-of-frequencies in the sample: `(r, f_r)` ascending.
    pub fn sample_histogram(&self) -> impl Iterator<Item = (u64, u64)> + '_ {
        self.sample.iter().map(|(&r, &f)| (r, f))
    }

    /// Horvitz–Thompson total of `w(r)` over all elements.
    fn total(&self, w: impl Fn(u64) -> f64) -> Est {
        let (mut s, mut v) = (0.0, 0.0);
        for (&r, &f) in &self.sample {
            let x = w(r);
            s += x * f as f64;
            v += x * x * f as f64;
        }
        Est {
            value: s / self.tau,
            standard_error: (v * (1.0 - self.tau)).sqrt() / self.tau,
        }
    }

    /// Estimated number of distinct elements seen exactly `r` times
    /// (`r = 1`: singletons, `r = 2`: doubletons).
    pub fn frequency(&self, r: u64) -> Est {
        self.total(|x| f64::from(u8::from(x == r)))
    }

    /// Estimated frequency histogram: `(r, F_r)` for every observed `r`.
    pub fn histogram(&self) -> Vec<(u64, Est)> {
        self.sample
            .keys()
            .map(|&r| (r, self.frequency(r)))
            .collect()
    }

    /// Estimated frequency moment `sum_r r^p F_r` (`p = 0`: richness,
    /// `p = 1`: total multiplicity).
    pub fn moment(&self, p: u32) -> Est {
        self.total(|r| (r as f64).powi(p as i32))
    }

    /// Estimated number of distinct elements (observed richness).
    pub fn richness(&self) -> Est {
        self.moment(0)
    }

    /// Abundance distribution: for every observed `r`, the fraction of
    /// distinct elements and the fraction of total multiplicity it holds.
    pub fn abundance_distribution(&self) -> Vec<(u64, f64, f64)> {
        let n: u64 = self.sample.values().sum();
        let m: f64 = self.sample.iter().map(|(&r, &f)| r as f64 * f as f64).sum();
        self.sample
            .iter()
            .map(|(&r, &f)| (r, f as f64 / n as f64, r as f64 * f as f64 / m))
            .collect()
    }

    /// Sequencing saturation `1 - distinct / total multiplicity`
    /// (`None` for an empty sample).
    pub fn saturation(&self) -> Option<f64> {
        let m = self.moment(1).value;
        (m > 0.0).then(|| 1.0 - self.richness().value / m)
    }

    /// Good–Turing sample coverage `1 - F_1 / total multiplicity`: the
    /// estimated share of further observations that hit already seen
    /// elements (`None` for an empty sample).
    pub fn coverage(&self) -> Option<f64> {
        let m = self.moment(1).value;
        (m > 0.0).then(|| 1.0 - self.frequency(1).value / m)
    }
}
