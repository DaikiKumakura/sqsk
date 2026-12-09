//! Exact small sets of 64-bit element hashes.
//!
//! While the number of distinct hashes is at most `capacity`, the set holds
//! all of them and reports the exact number of distinct hashes. Distinct
//! hashes equal distinct elements except for 64-bit collisions, whose
//! probability is reported by `sqsk_hash::collision_probability`. Once the
//! capacity is exceeded the set is marked overflowed and no longer answers.

#![forbid(unsafe_code)]

use sqsk_types::{
    Cardinality, Estimate, EstimateStatus, InsertHash, Mergeable, Sketch, SketchError,
};
use std::collections::BTreeSet;

/// Exact set of hashes with a capacity bound.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ExactSmallSet {
    capacity: u32,
    hashes: BTreeSet<u64>,
    overflowed: bool,
}

impl ExactSmallSet {
    /// New empty set.
    pub fn new(capacity: u32) -> Self {
        Self {
            capacity,
            hashes: BTreeSet::new(),
            overflowed: false,
        }
    }

    /// Capacity.
    pub fn capacity(&self) -> u32 {
        self.capacity
    }

    /// Whether the capacity was exceeded.
    pub fn overflowed(&self) -> bool {
        self.overflowed
    }

    /// Hashes in ascending order (empty once overflowed).
    pub fn hashes(&self) -> impl Iterator<Item = u64> + '_ {
        self.hashes.iter().copied()
    }

    /// Insert a hash.
    pub fn add(&mut self, h: u64) {
        if self.overflowed {
            return;
        }
        self.hashes.insert(h);
        if self.hashes.len() > self.capacity as usize {
            self.overflowed = true;
            self.hashes.clear();
        }
    }

    /// Restore from parts; hashes must be strictly increasing.
    pub fn from_parts(
        capacity: u32,
        overflowed: bool,
        hashes: &[u64],
    ) -> Result<Self, SketchError> {
        if overflowed && !hashes.is_empty() {
            return Err(SketchError::InvalidState(
                "overflowed set must be empty".into(),
            ));
        }
        if hashes.len() > capacity as usize {
            return Err(SketchError::InvalidState(
                "more hashes than capacity".into(),
            ));
        }
        if hashes.windows(2).any(|w| w[0] >= w[1]) {
            return Err(SketchError::InvalidState(
                "hashes not strictly increasing".into(),
            ));
        }
        Ok(Self {
            capacity,
            hashes: hashes.iter().copied().collect(),
            overflowed,
        })
    }

    /// Number of hashes present in both sets, when both are exact.
    pub fn intersection_size(&self, other: &Self) -> Option<u64> {
        if self.overflowed || other.overflowed {
            return None;
        }
        Some(self.hashes.intersection(&other.hashes).count() as u64)
    }
}

impl Sketch for ExactSmallSet {
    fn algorithm(&self) -> &'static str {
        "exact-small-set"
    }
}

impl InsertHash for ExactSmallSet {
    fn insert_hash(&mut self, hash: u64) {
        self.add(hash);
    }
}

impl Cardinality for ExactSmallSet {
    fn estimate_cardinality(&self) -> Estimate {
        if self.overflowed {
            return Estimate {
                value: None,
                status: EstimateStatus::Saturated,
                estimator: "exact-distinct-hashes",
                estimator_version: 1,
                uncertainty: None,
                iterations: None,
            };
        }
        Estimate::exact(self.hashes.len() as f64, "exact-distinct-hashes")
    }
}

impl Mergeable for ExactSmallSet {
    /// Union; the merged capacity is the smaller capacity, so the result is
    /// identical to inserting the union into a set with that capacity.
    fn merge(&mut self, other: &Self) -> Result<(), SketchError> {
        self.capacity = self.capacity.min(other.capacity);
        if self.overflowed || other.overflowed {
            self.overflowed = true;
            self.hashes.clear();
            return Ok(());
        }
        self.hashes.extend(other.hashes.iter().copied());
        if self.hashes.len() > self.capacity as usize {
            self.overflowed = true;
            self.hashes.clear();
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    proptest! {
        #[test]
        fn merge_equals_union(xs in proptest::collection::vec(any::<u64>(), 0..60), ys in proptest::collection::vec(any::<u64>(), 0..60), cap in 0u32..100) {
            let mk = |v: &[u64]| { let mut s = ExactSmallSet::new(cap); for &h in v { s.add(h); } s };
            let mut a = mk(&xs);
            a.merge(&mk(&ys)).unwrap();
            let all: Vec<u64> = xs.iter().chain(&ys).copied().collect();
            prop_assert_eq!(a, mk(&all));
        }
    }

    #[test]
    fn exact_and_overflow() {
        let mut s = ExactSmallSet::new(3);
        for h in [5, 1, 5, 9] {
            s.add(h);
        }
        assert_eq!(s.estimate_cardinality().value, Some(3.0));
        assert_eq!(s.estimate_cardinality().status, EstimateStatus::Exact);
        s.add(10);
        assert!(s.overflowed());
        assert_eq!(s.estimate_cardinality().value, None);
        assert!(ExactSmallSet::from_parts(3, false, &[2, 1]).is_err());
    }
}
