//! Bottom-k sketch: the `k` smallest distinct 64-bit hashes (sourmash's
//! fixed-size "num" MinHash), optionally with abundances.
//!
//! Distinct count: exact below `k`, else the unbiased KMV estimator
//! `(k - 1) / (h_k / 2^64)` (Bar-Yossef et al. 2002; Giroire 2009).
//! Jaccard: the fraction of the `k` smallest hashes of `A ∪ B` present in
//! both (Broder 1997; Cohen and Kaplan 2007), as sourmash computes it.

#![forbid(unsafe_code)]

use sqsk_types::{
    Cardinality, Estimate, EstimateStatus, InsertHash, Mergeable, Sketch, SketchError,
    relative_interval,
};
use std::collections::BTreeMap;

/// Bottom-k sketch.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BottomK {
    k: usize,
    track_abundance: bool,
    hashes: BTreeMap<u64, u64>,
}

impl BottomK {
    /// New empty sketch keeping `k >= 1` hashes.
    pub fn new(k: usize, track_abundance: bool) -> Result<Self, SketchError> {
        if k == 0 || k > 1 << 24 {
            return Err(SketchError::InvalidParameter(format!(
                "k = {k} outside 1..=2^24"
            )));
        }
        Ok(Self {
            k,
            track_abundance,
            hashes: BTreeMap::new(),
        })
    }

    /// Restore from sorted hashes (and abundances when tracked).
    pub fn from_parts(
        k: usize,
        hashes: &[u64],
        abundances: Option<&[u64]>,
    ) -> Result<Self, SketchError> {
        let mut s = Self::new(k, abundances.is_some())?;
        if hashes.len() > k || hashes.windows(2).any(|w| w[0] >= w[1]) {
            return Err(SketchError::InvalidState(
                "hashes not strictly increasing or more than k".into(),
            ));
        }
        match abundances {
            Some(a) if a.len() != hashes.len() || a.contains(&0) => {
                return Err(SketchError::InvalidState("invalid abundances".into()));
            }
            _ => {}
        }
        s.hashes = hashes
            .iter()
            .enumerate()
            .map(|(i, &h)| (h, abundances.map_or(1, |a| a[i])))
            .collect();
        Ok(s)
    }

    /// `k`.
    pub fn k(&self) -> usize {
        self.k
    }

    /// Whether abundances are tracked.
    pub fn track_abundance(&self) -> bool {
        self.track_abundance
    }

    /// Retained hashes in increasing order.
    pub fn hashes(&self) -> impl ExactSizeIterator<Item = u64> + '_ {
        self.hashes.keys().copied()
    }

    /// Retained hashes with abundances.
    pub fn hashes_with_abundance(&self) -> impl ExactSizeIterator<Item = (u64, u64)> + '_ {
        self.hashes.iter().map(|(&h, &a)| (h, a))
    }

    /// Number of retained hashes.
    pub fn len(&self) -> usize {
        self.hashes.len()
    }

    /// Whether empty.
    pub fn is_empty(&self) -> bool {
        self.hashes.is_empty()
    }

    fn insert(&mut self, h: u64, n: u64) {
        if let Some(a) = self.hashes.get_mut(&h) {
            if self.track_abundance {
                *a = a.saturating_add(n);
            }
            return;
        }
        if self.hashes.len() < self.k {
            self.hashes
                .insert(h, if self.track_abundance { n } else { 1 });
        } else if let Some((&max, _)) = self.hashes.last_key_value()
            && h < max
        {
            self.hashes.pop_last();
            self.hashes
                .insert(h, if self.track_abundance { n } else { 1 });
        }
    }

    /// Insert a hash.
    pub fn add(&mut self, h: u64) {
        self.insert(h, 1);
    }

    /// Jaccard estimate; `None` when both are empty.
    pub fn jaccard(&self, other: &Self) -> Result<Option<f64>, SketchError> {
        if self.k != other.k {
            return Err(SketchError::Incompatible("different k".into()));
        }
        let mut u = Self::new(self.k, false)?;
        for h in self.hashes().chain(other.hashes()) {
            u.insert(h, 1);
        }
        if u.is_empty() {
            return Ok(None);
        }
        let common = u
            .hashes()
            .filter(|h| self.hashes.contains_key(h) && other.hashes.contains_key(h))
            .count();
        Ok(Some(common as f64 / u.len() as f64))
    }

    /// Distinct-count estimate.
    pub fn estimate(&self) -> Estimate {
        let mut est = Estimate {
            value: None,
            status: EstimateStatus::Ok,
            estimator: "bottom-k-kmv",
            estimator_version: 1,
            uncertainty: None,
            iterations: None,
        };
        let c = self.hashes.len();
        if c < self.k {
            est.value = Some(c as f64);
            est.status = if c == 0 {
                EstimateStatus::Empty
            } else {
                EstimateStatus::Exact
            };
            return est;
        }
        let hk = *self.hashes.keys().next_back().expect("k >= 1") as f64 + 1.0;
        let n = (self.k as f64 - 1.0) / (hk / 2f64.powi(64));
        est.value = Some(n);
        if self.k > 2 {
            // Var/n^2 of the unbiased KMV estimator is 1/(k-2) (asymptotically).
            est.uncertainty = Some(relative_interval(
                n,
                1.0 / (self.k as f64 - 2.0).sqrt(),
                0.95,
                "kmv-asymptotic",
            ));
        }
        est
    }
}

impl Sketch for BottomK {
    fn algorithm(&self) -> &'static str {
        "bottom-k"
    }
}

impl InsertHash for BottomK {
    fn insert_hash(&mut self, hash: u64) {
        self.add(hash);
    }
}

impl Cardinality for BottomK {
    fn estimate_cardinality(&self) -> Estimate {
        self.estimate()
    }
}

impl Mergeable for BottomK {
    /// Union keeping the `k` smallest hashes (abundances add).
    fn merge(&mut self, other: &Self) -> Result<(), SketchError> {
        if self.k != other.k || self.track_abundance != other.track_abundance {
            return Err(SketchError::Incompatible(
                "different k or abundance tracking".into(),
            ));
        }
        for (h, n) in other.hashes_with_abundance() {
            self.insert(h, n);
        }
        Ok(())
    }
}
