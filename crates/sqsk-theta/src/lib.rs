//! Theta sketch (KMV with QuickSelect rebuild) and set operations.
//!
//! Follows the Apache DataSketches theta sketch semantics (used as the parity
//! reference): a 64-bit hash `h` contributes the 63-bit value `h >> 1`; values
//! `0` and `>= theta` are ignored. The sketch keeps at most
//! `floor(15/16 * 2^(lg_k+1))` values; when that is exceeded it keeps the `k`
//! smallest and sets `theta` to the `(k+1)`-th smallest. The estimate is
//! `retained / (theta / (2^63 - 1))`.
//!
//! References: Dasgupta, Lang, Rhodes and Thaler, "A framework for estimating
//! stream expression cardinalities", ICDT 2016; Apache DataSketches
//! documentation (Theta sketch framework).

#![forbid(unsafe_code)]

use sqsk_types::{
    Cardinality, Estimate, EstimateStatus, InsertHash, Mergeable, Sketch, SketchError,
    relative_interval,
};
use std::collections::BTreeSet;

/// Largest theta (no sampling): `2^63 - 1`.
pub const MAX_THETA: u64 = i64::MAX as u64;
/// Smallest supported `lg_k`.
pub const MIN_LG_K: u8 = 5;
/// Largest supported `lg_k`.
pub const MAX_LG_K: u8 = 26;

/// Theta sketch.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ThetaSketch {
    lg_k: u8,
    theta: u64,
    entries: BTreeSet<u64>,
}

impl ThetaSketch {
    /// New empty sketch with nominal size `k = 2^lg_k`.
    pub fn new(lg_k: u8) -> Result<Self, SketchError> {
        if !(MIN_LG_K..=MAX_LG_K).contains(&lg_k) {
            return Err(SketchError::InvalidParameter(format!(
                "lg_k = {lg_k} outside {MIN_LG_K}..={MAX_LG_K}"
            )));
        }
        Ok(Self {
            lg_k,
            theta: MAX_THETA,
            entries: BTreeSet::new(),
        })
    }

    /// Restore from parts (entries strictly increasing, each in `1..theta`).
    pub fn from_parts(lg_k: u8, theta: u64, entries: &[u64]) -> Result<Self, SketchError> {
        let mut s = Self::new(lg_k)?;
        if theta == 0 || theta > MAX_THETA {
            return Err(SketchError::InvalidState("theta out of range".into()));
        }
        if entries.windows(2).any(|w| w[0] >= w[1]) {
            return Err(SketchError::InvalidState(
                "entries not strictly increasing".into(),
            ));
        }
        if entries.first() == Some(&0) || entries.last().is_some_and(|&e| e >= theta) {
            return Err(SketchError::InvalidState("entry outside 1..theta".into()));
        }
        if entries.len() > s.capacity() {
            return Err(SketchError::InvalidState(
                "more entries than capacity".into(),
            ));
        }
        s.theta = theta;
        s.entries = entries.iter().copied().collect();
        Ok(s)
    }

    /// `lg_k`.
    pub fn lg_k(&self) -> u8 {
        self.lg_k
    }

    /// Nominal size `k`.
    pub fn k(&self) -> usize {
        1 << self.lg_k
    }

    /// Current theta in `1..=2^63-1`.
    pub fn theta(&self) -> u64 {
        self.theta
    }

    /// Theta as a sampling fraction.
    pub fn theta_fraction(&self) -> f64 {
        self.theta as f64 / MAX_THETA as f64
    }

    /// Retained 63-bit values in increasing order.
    pub fn entries(&self) -> impl ExactSizeIterator<Item = u64> + '_ {
        self.entries.iter().copied()
    }

    /// Number of retained values.
    pub fn num_retained(&self) -> usize {
        self.entries.len()
    }

    /// Whether no value is retained and theta is unchanged.
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty() && self.theta == MAX_THETA
    }

    fn capacity(&self) -> usize {
        (15 << (self.lg_k + 1)) / 16
    }

    fn insert_value(&mut self, v: u64) {
        if v == 0 || v >= self.theta {
            return;
        }
        if self.entries.insert(v) && self.entries.len() > self.capacity() {
            self.rebuild(self.k());
        }
    }

    /// Keep the `keep` smallest values; theta becomes the next value.
    fn rebuild(&mut self, keep: usize) {
        if let Some(&t) = self.entries.iter().nth(keep) {
            self.theta = t;
            self.entries = self.entries.range(..t).copied().collect();
        }
    }

    /// Insert a 64-bit hash.
    pub fn add(&mut self, hash: u64) {
        self.insert_value(hash >> 1);
    }

    /// Estimate of the distinct count with a binomial normal-approximation interval.
    pub fn estimate(&self) -> Estimate {
        let c = self.entries.len() as f64;
        let mut est = Estimate {
            value: None,
            status: EstimateStatus::Ok,
            estimator: "theta-kmv",
            estimator_version: 1,
            uncertainty: None,
            iterations: None,
        };
        if self.theta == MAX_THETA {
            est.value = Some(c);
            est.status = if c == 0.0 {
                EstimateStatus::Empty
            } else {
                EstimateStatus::Exact
            };
            return est;
        }
        let p = self.theta_fraction();
        let n = c / p;
        est.value = Some(n);
        if c == 0.0 {
            est.status = EstimateStatus::BelowDetectionLimit;
        } else {
            est.uncertainty = Some(relative_interval(
                n,
                ((1.0 - p) / c).sqrt(),
                0.95,
                "binomial-sampling-normal-approximation",
            ));
        }
        est
    }

    /// Union with nominal size `2^lg_k` (DataSketches `theta_union`): theta is
    /// the minimum input theta, values are inserted with the rebuild rule, and
    /// the result keeps at most `k` values.
    pub fn union(lg_k: u8, inputs: &[&Self]) -> Result<Self, SketchError> {
        let mut u = Self::new(lg_k)?;
        u.theta = inputs.iter().map(|s| s.theta).min().unwrap_or(MAX_THETA);
        for s in inputs {
            for &v in &s.entries {
                u.insert_value(v);
            }
        }
        if u.entries.len() > u.k() {
            u.rebuild(u.k());
        }
        Ok(u)
    }

    /// Intersection: values below the minimum theta present in both.
    pub fn intersection(&self, other: &Self) -> Self {
        let theta = self.theta.min(other.theta);
        let entries = self
            .entries
            .range(..theta)
            .filter(|v| other.entries.contains(v))
            .copied()
            .collect();
        Self {
            lg_k: self.lg_k.max(other.lg_k),
            theta,
            entries,
        }
    }

    /// Difference A \ B: values of A below the minimum theta absent from B.
    pub fn a_not_b(&self, other: &Self) -> Self {
        let theta = self.theta.min(other.theta);
        let entries = self
            .entries
            .range(..theta)
            .filter(|v| !other.entries.contains(v))
            .copied()
            .collect();
        Self {
            lg_k: self.lg_k,
            theta,
            entries,
        }
    }
}

impl Sketch for ThetaSketch {
    fn algorithm(&self) -> &'static str {
        "theta"
    }
}

impl InsertHash for ThetaSketch {
    fn insert_hash(&mut self, hash: u64) {
        self.add(hash);
    }
}

impl Cardinality for ThetaSketch {
    fn estimate_cardinality(&self) -> Estimate {
        self.estimate()
    }
}

impl Mergeable for ThetaSketch {
    /// Union with the smaller `lg_k` of the two.
    fn merge(&mut self, other: &Self) -> Result<(), SketchError> {
        *self = Self::union(self.lg_k.min(other.lg_k), &[self, other])?;
        Ok(())
    }
}
