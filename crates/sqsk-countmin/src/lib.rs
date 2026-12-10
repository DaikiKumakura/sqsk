//! Count-Min sketch (Cormode and Muthukrishnan 2005) with the hashing of
//! Apache DataSketches Java 9.1.0 (`org.apache.datasketches.count`), so that
//! estimates are identical to DataSketches for the same items:
//! - row seeds: the first `hashes` values of `java.util.Random(seed).nextLong()`;
//! - an item is the 8-byte little-endian encoding of a 64-bit value (an SQSK
//!   element hash);
//! - bucket in row `i`: `floorMod(h1, buckets)` where `h1` is the first half
//!   of MurmurHash3 x64_128 of the item with the 64-bit row seed, read as a
//!   signed integer;
//! - upper bound: `estimate + trunc(e / buckets * total_weight)`.
//!
//! Estimates never underestimate; with probability at least
//! `1 - exp(-hashes)` they exceed the true count by at most
//! `e / buckets * total_weight`.

#![forbid(unsafe_code)]

use sqsk_hash::murmur3_x64_128_seed64;
use sqsk_types::{Mergeable, Sketch, SketchError};

/// Largest number of hash rows (DataSketches stores it as a signed byte).
pub const MAX_HASHES: u8 = 127;

/// `java.util.Random(seed)`: the first `n` values of `nextLong()`.
fn java_random_longs(seed: u64, n: usize) -> Vec<u64> {
    const MULT: u64 = 0x5_DEEC_E66D;
    const MASK: u64 = (1 << 48) - 1;
    let mut state = (seed ^ MULT) & MASK;
    let mut next32 = || {
        state = state.wrapping_mul(MULT).wrapping_add(0xB) & MASK;
        (state >> 16) as u32 as i32
    };
    (0..n)
        .map(|_| {
            let hi = i64::from(next32()) << 32;
            let lo = i64::from(next32());
            hi.wrapping_add(lo) as u64
        })
        .collect()
}

/// Count-Min sketch with unsigned counters.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CountMin {
    hashes: u8,
    buckets: u32,
    seed: u64,
    row_seeds: Vec<u64>,
    counts: Vec<u64>,
    total: u64,
}

impl CountMin {
    /// New empty sketch: `1 <= hashes <= 127`, `buckets >= 3`,
    /// `hashes * buckets < 2^30` (the DataSketches limits).
    pub fn new(hashes: u8, buckets: u32, seed: u64) -> Result<Self, SketchError> {
        if hashes == 0 || hashes > MAX_HASHES {
            return Err(SketchError::InvalidParameter(format!(
                "hashes = {hashes} outside 1..=127"
            )));
        }
        if buckets < 3 {
            return Err(SketchError::InvalidParameter(format!(
                "buckets = {buckets} < 3"
            )));
        }
        if u64::from(hashes) * u64::from(buckets) >= 1 << 30 {
            return Err(SketchError::InvalidParameter(
                "hashes * buckets >= 2^30".into(),
            ));
        }
        Ok(Self {
            hashes,
            buckets,
            seed,
            row_seeds: java_random_longs(seed, hashes as usize),
            counts: vec![0; hashes as usize * buckets as usize],
            total: 0,
        })
    }

    /// Restore from counters (row-major, `hashes * buckets` values) and the
    /// total weight, which must equal every row's sum.
    pub fn from_parts(
        hashes: u8,
        buckets: u32,
        seed: u64,
        counts: &[u64],
        total: u64,
    ) -> Result<Self, SketchError> {
        let mut s = Self::new(hashes, buckets, seed)?;
        if counts.len() != s.counts.len() {
            return Err(SketchError::InvalidState(
                "counter count differs from hashes * buckets".into(),
            ));
        }
        for row in counts.chunks(buckets as usize) {
            let sum = row.iter().try_fold(0u64, |a, &c| a.checked_add(c));
            if sum != Some(total) {
                return Err(SketchError::InvalidState(
                    "row sum differs from total weight".into(),
                ));
            }
        }
        s.counts.copy_from_slice(counts);
        s.total = total;
        Ok(s)
    }

    /// Number of hash rows.
    pub fn hashes(&self) -> u8 {
        self.hashes
    }

    /// Buckets per row.
    pub fn buckets(&self) -> u32 {
        self.buckets
    }

    /// Seed.
    pub fn seed(&self) -> u64 {
        self.seed
    }

    /// Counters, row-major.
    pub fn counts(&self) -> &[u64] {
        &self.counts
    }

    /// Total inserted weight.
    pub fn total_weight(&self) -> u64 {
        self.total
    }

    fn locations(&self, item: u64) -> impl Iterator<Item = usize> + '_ {
        let bytes = item.to_le_bytes();
        let b = i64::from(self.buckets);
        self.row_seeds.iter().enumerate().map(move |(i, &rs)| {
            let h1 = murmur3_x64_128_seed64(&bytes, rs).0 as i64;
            i * self.buckets as usize + h1.rem_euclid(b) as usize
        })
    }

    /// Add `weight` occurrences of `item` (saturating; a sum that saturates
    /// breaks the row-sum invariant only beyond 2^64 total weight).
    pub fn update(&mut self, item: u64, weight: u64) {
        self.total = self.total.saturating_add(weight);
        let locs: Vec<usize> = self.locations(item).collect();
        for l in locs {
            self.counts[l] = self.counts[l].saturating_add(weight);
        }
    }

    /// Estimated count (never below the true count).
    pub fn estimate(&self, item: u64) -> u64 {
        self.locations(item)
            .map(|l| self.counts[l])
            .min()
            .unwrap_or(0)
    }

    /// Relative error `e / buckets` of the additive bound.
    pub fn relative_error(&self) -> f64 {
        std::f64::consts::E / f64::from(self.buckets)
    }

    /// Upper bound `estimate + trunc(e / buckets * total)` (DataSketches'
    /// bound), holding with probability at least [`CountMin::confidence`].
    pub fn upper_bound(&self, item: u64) -> u64 {
        self.estimate(item)
            .saturating_add((self.relative_error() * self.total as f64) as u64)
    }

    /// Probability `1 - exp(-hashes)` with which the bound holds.
    pub fn confidence(&self) -> f64 {
        1.0 - (-f64::from(self.hashes)).exp()
    }
}

impl Sketch for CountMin {
    fn algorithm(&self) -> &'static str {
        "count-min"
    }
}

impl Mergeable for CountMin {
    /// Element-wise sum (requires identical hashes, buckets and seed).
    fn merge(&mut self, o: &Self) -> Result<(), SketchError> {
        if (self.hashes, self.buckets, self.seed) != (o.hashes, o.buckets, o.seed) {
            return Err(SketchError::Incompatible(
                "Count-Min hashes, buckets or seed differ".into(),
            ));
        }
        for (a, &b) in self.counts.iter_mut().zip(&o.counts) {
            *a = a.saturating_add(b);
        }
        self.total = self.total.saturating_add(o.total);
        Ok(())
    }
}
