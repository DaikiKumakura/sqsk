//! FracMinHash (scaled MinHash): keeps every hash `h <= max_hash`, where
//! `max_hash = round(2^64 / scaled)` as in sourmash. A sketch is a uniform
//! hash-based sample of rate about `1 / scaled`, so samples of different
//! datasets with the same scaled value can be compared directly.
//!
//! References: Irber et al., "Lightweight compositional analysis of
//! metagenomes with FracMinHash and minimum metagenome covers", bioRxiv
//! 2022; Hera, Pierce-Ward and Koslicki, "Deriving confidence intervals for
//! mutation rates across a wide range of evolutionary distances using
//! FracMinHash", Genome Research 33 (2023).

#![forbid(unsafe_code)]

use sqsk_types::{
    Cardinality, Estimate, EstimateStatus, InsertHash, Mergeable, Sketch, SketchError,
    relative_interval,
};
use std::collections::BTreeMap;

/// FracMinHash sketch, optionally tracking abundances.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FracMinHash {
    scaled: u64,
    max_hash: u64,
    track_abundance: bool,
    hashes: BTreeMap<u64, u64>,
}

/// sourmash's `max_hash` for a scaled value, as its Rust core computes it:
/// `(u64::MAX as f64 / scaled as f64) as u64`, i.e. `2^64 / scaled` in double
/// precision truncated toward zero (`scaled = 1` keeps everything). Python's
/// `_get_max_hash_for_scaled` rounds instead and is not what signatures hold.
pub fn max_hash_for_scaled(scaled: u64) -> u64 {
    if scaled <= 1 {
        return u64::MAX;
    }
    (u64::MAX as f64 / scaled as f64) as u64
}

/// The scaled value whose [`max_hash_for_scaled`] is `max_hash`, if any.
pub fn scaled_for_max_hash(max_hash: u64) -> Option<u64> {
    if max_hash == 0 {
        return None;
    }
    let guess = (u64::MAX as f64 / max_hash as f64).round() as u64;
    (guess.saturating_sub(2)..=guess.saturating_add(2))
        .filter(|&s| s >= 1 && s <= u64::from(u32::MAX))
        .find(|&s| max_hash_for_scaled(s) == max_hash)
}

impl FracMinHash {
    /// New empty sketch.
    pub fn new(scaled: u64, track_abundance: bool) -> Result<Self, SketchError> {
        if scaled == 0 {
            return Err(SketchError::InvalidParameter("scaled must be >= 1".into()));
        }
        Ok(Self {
            scaled,
            max_hash: max_hash_for_scaled(scaled),
            track_abundance,
            hashes: BTreeMap::new(),
        })
    }

    /// Scaled factor.
    pub fn scaled(&self) -> u64 {
        self.scaled
    }

    /// Largest retained hash.
    pub fn max_hash(&self) -> u64 {
        self.max_hash
    }

    /// Whether abundances are tracked.
    pub fn track_abundance(&self) -> bool {
        self.track_abundance
    }

    /// Retained hashes in increasing order.
    pub fn hashes(&self) -> impl ExactSizeIterator<Item = u64> + '_ {
        self.hashes.keys().copied()
    }

    /// Retained hashes with abundances (1 when abundances are not tracked).
    pub fn hashes_with_abundance(&self) -> impl ExactSizeIterator<Item = (u64, u64)> + '_ {
        self.hashes.iter().map(|(&h, &a)| (h, a))
    }

    /// Number of retained hashes.
    pub fn len(&self) -> usize {
        self.hashes.len()
    }

    /// Whether no hash is retained.
    pub fn is_empty(&self) -> bool {
        self.hashes.is_empty()
    }

    /// Insert a hash.
    pub fn add(&mut self, h: u64) {
        if h <= self.max_hash {
            let a = self.hashes.entry(h).or_insert(0);
            if self.track_abundance {
                *a = a.saturating_add(1);
            } else {
                *a = 1;
            }
        }
    }

    /// Restore from sorted hashes (and abundances when tracked).
    pub fn from_parts(
        scaled: u64,
        hashes: &[u64],
        abundances: Option<&[u64]>,
    ) -> Result<Self, SketchError> {
        let mut s = Self::new(scaled, abundances.is_some())?;
        if hashes.windows(2).any(|w| w[0] >= w[1]) {
            return Err(SketchError::InvalidState(
                "hashes not strictly increasing".into(),
            ));
        }
        if hashes.last().is_some_and(|&h| h > s.max_hash) {
            return Err(SketchError::InvalidState("hash above max_hash".into()));
        }
        match abundances {
            Some(a) if a.len() != hashes.len() => {
                return Err(SketchError::InvalidState("abundance count mismatch".into()));
            }
            Some(a) if a.contains(&0) => {
                return Err(SketchError::InvalidState("zero abundance".into()));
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

    /// Downsample to a larger scaled value (fewer hashes).
    pub fn downsample(&self, scaled: u64) -> Result<Self, SketchError> {
        if scaled < self.scaled {
            return Err(SketchError::InvalidParameter(format!(
                "cannot downsample from scaled {} to the smaller {scaled}",
                self.scaled
            )));
        }
        let mut s = Self::new(scaled, self.track_abundance)?;
        s.hashes = self
            .hashes
            .range(..=s.max_hash)
            .map(|(&h, &a)| (h, a))
            .collect();
        Ok(s)
    }

    fn common_scale(a: &Self, b: &Self) -> Result<(Self, Self), SketchError> {
        let scaled = a.scaled.max(b.scaled);
        Ok((a.downsample(scaled)?, b.downsample(scaled)?))
    }

    /// Number of hashes shared with `other` after downsampling both to the larger scaled.
    pub fn intersection_size(&self, other: &Self) -> Result<u64, SketchError> {
        let (a, b) = Self::common_scale(self, other)?;
        Ok(a.hashes.keys().filter(|h| b.hashes.contains_key(h)).count() as u64)
    }

    /// Containment of self in other: `|A ∩ B| / |A|` on the samples; `None` if A is empty.
    pub fn containment_in(&self, other: &Self) -> Result<Option<f64>, SketchError> {
        let (a, b) = Self::common_scale(self, other)?;
        if a.is_empty() {
            return Ok(None);
        }
        let i = a.hashes.keys().filter(|h| b.hashes.contains_key(h)).count();
        Ok(Some(i as f64 / a.len() as f64))
    }

    /// Jaccard index `|A ∩ B| / |A ∪ B|` on the samples; `None` if both are empty.
    pub fn jaccard(&self, other: &Self) -> Result<Option<f64>, SketchError> {
        let (a, b) = Self::common_scale(self, other)?;
        let i = a.hashes.keys().filter(|h| b.hashes.contains_key(h)).count();
        let u = a.len() + b.len() - i;
        Ok((u > 0).then(|| i as f64 / u as f64))
    }

    /// Distinct-count estimate `|sample| * scaled` with a normal-approximation
    /// interval from the binomial sampling variance (`se ≈ scaled * sqrt(|sample|)`).
    pub fn estimate(&self) -> Estimate {
        let c = self.hashes.len() as f64;
        let s = self.scaled as f64;
        let mut est = Estimate {
            value: Some(c * s),
            status: EstimateStatus::Ok,
            estimator: "fracminhash-scaled-count",
            estimator_version: 1,
            uncertainty: None,
            iterations: None,
        };
        if self.scaled == 1 {
            est.status = EstimateStatus::Exact;
        } else if self.hashes.is_empty() {
            est.status = EstimateStatus::BelowDetectionLimit;
        } else {
            let rse = ((1.0 - 1.0 / s) / c).sqrt();
            est.uncertainty = Some(relative_interval(
                c * s,
                rse,
                0.95,
                "binomial-sampling-normal-approximation",
            ));
        }
        est
    }
}

impl Sketch for FracMinHash {
    fn algorithm(&self) -> &'static str {
        "fracminhash"
    }
}

impl InsertHash for FracMinHash {
    fn insert_hash(&mut self, hash: u64) {
        self.add(hash);
    }
}

impl Cardinality for FracMinHash {
    fn estimate_cardinality(&self) -> Estimate {
        self.estimate()
    }
}

impl Mergeable for FracMinHash {
    /// Union (abundances add); the result has the larger scaled value.
    fn merge(&mut self, other: &Self) -> Result<(), SketchError> {
        if self.track_abundance != other.track_abundance {
            return Err(SketchError::Incompatible(
                "abundance tracking differs".into(),
            ));
        }
        let (mut a, b) = Self::common_scale(self, other)?;
        for (h, n) in b.hashes {
            let e = a.hashes.entry(h).or_insert(0);
            *e = if a.track_abundance {
                e.saturating_add(n)
            } else {
                1
            };
        }
        *self = a;
        Ok(())
    }
}
