//! ProbMinHash (Ertl 2020, ProbMinHash1) for the probability Jaccard
//! similarity of weighted sets (ADR-0018):
//!
//! `J_P(A, B) = sum_{x in A∩B} 1 / sum_y max(a_y / a_x, b_y / b_x)`.
//!
//! `J_P` is invariant to scaling all weights of a set, so it compares
//! compositions (e.g. k-mer abundances at different sequencing depths). It is
//! not the weighted Jaccard `sum min / sum max`.
//!
//! Weights are the exact multiplicities of the elements, aggregated over the
//! whole input before the signature is computed (MEMO 16.4). Merging two
//! signatures of partial counts would not give the signature of the summed
//! weights, so merge is rejected.
//!
//! Each element `d` with weight `w` emits points `x_1 < x_2 < ...` with
//! `Exp(1) / w` increments and uniform labels in `0..m`; component `j` keeps
//! the element with the smallest point labelled `j`. Per label this is a
//! Poisson process of rate `w / m`, so `P(z_j(A) = z_j(B)) = J_P` (P-MinHash,
//! Moulton and Jiang 2018). Generation stops once points exceed every stored
//! value. Randomness is SplitMix64 seeded by the element hash; logarithms use
//! a portable routine of basic IEEE operations, so signatures are identical
//! on every platform.

#![forbid(unsafe_code)]

use sqsk_hash::SplitMix64;
use sqsk_types::{Mergeable, Sketch, SketchError};
use std::collections::BTreeMap;

/// Largest signature size.
pub const MAX_M: u32 = 1 << 16;

/// Natural logarithm of a positive finite `x`, from `+ - * /` only
/// (deterministic across platforms; error within a few ulp).
pub fn portable_ln(x: f64) -> f64 {
    debug_assert!(x > 0.0 && x.is_finite());
    let bits = x.to_bits();
    let (mut m, mut e) = if bits >> 52 == 0 {
        // subnormal: scale into the normal range
        let y = x * 2f64.powi(54);
        let b = y.to_bits();
        (
            f64::from_bits((b & ((1u64 << 52) - 1)) | (1023u64 << 52)),
            ((b >> 52) as i64) - 1023 - 54,
        )
    } else {
        (
            f64::from_bits((bits & ((1u64 << 52) - 1)) | (1023u64 << 52)),
            ((bits >> 52) as i64) - 1023,
        )
    };
    if m > std::f64::consts::SQRT_2 {
        m *= 0.5;
        e += 1;
    }
    // ln m = 2 atanh(s), s = (m - 1) / (m + 1), |s| < 0.1716
    let s = (m - 1.0) / (m + 1.0);
    let s2 = s * s;
    let mut term = s;
    let mut sum = 0.0;
    let mut k = 1.0;
    while k < 40.0 {
        sum += term / k;
        term *= s2;
        k += 2.0;
    }
    const LN2_HI: f64 = 6.931_471_803_691_238e-1;
    const LN2_LO: f64 = 1.908_214_929_270_587_7e-10;
    let e = e as f64;
    e * LN2_HI + (2.0 * sum + e * LN2_LO)
}

fn exp1(r: &mut SplitMix64) -> f64 {
    // U in (0, 1]
    let u = ((r.next() >> 11) + 1) as f64 * (1.0 / (1u64 << 53) as f64);
    -portable_ln(u)
}

/// Max over `q` with point updates (segment tree).
struct MaxTracker {
    n: usize,
    t: Vec<f64>,
}

impl MaxTracker {
    fn new(m: usize) -> Self {
        let n = m.next_power_of_two();
        // Unused leaves hold -inf so that they never dominate the maximum.
        let mut t = vec![f64::NEG_INFINITY; 2 * n];
        t[n..n + m].fill(f64::INFINITY);
        for p in (1..n).rev() {
            t[p] = t[2 * p].max(t[2 * p + 1]);
        }
        Self { n, t }
    }
    fn max(&self) -> f64 {
        self.t[1]
    }
    fn set(&mut self, i: usize, v: f64) {
        let mut p = i + self.n;
        self.t[p] = v;
        while p > 1 {
            p /= 2;
            self.t[p] = self.t[2 * p].max(self.t[2 * p + 1]);
        }
    }
}

/// ProbMinHash sketch: exact element weights while building, a signature of
/// `m` element hashes once computed or decoded.
#[derive(Debug, Clone)]
pub struct ProbMinHash {
    m: u32,
    counts: BTreeMap<u64, u64>,
    signature: Option<Signature>,
}

/// Computed signature.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Signature {
    /// Number of distinct elements.
    pub distinct: u64,
    /// Total weight.
    pub total_weight: u64,
    /// Element hash per component (all 0 when `distinct = 0`).
    pub components: Vec<u64>,
}

impl PartialEq for ProbMinHash {
    fn eq(&self, o: &Self) -> bool {
        self.m == o.m && self.signature() == o.signature()
    }
}

impl ProbMinHash {
    /// New empty sketch with `1 <= m <= 2^16` components.
    pub fn new(m: u32) -> Result<Self, SketchError> {
        if m == 0 || m > MAX_M {
            return Err(SketchError::InvalidParameter(format!(
                "ProbMinHash m = {m} outside 1..=65536"
            )));
        }
        Ok(Self {
            m,
            counts: BTreeMap::new(),
            signature: None,
        })
    }

    /// Restore a computed signature (no further additions possible).
    pub fn from_signature(m: u32, sig: Signature) -> Result<Self, SketchError> {
        let mut s = Self::new(m)?;
        if sig.components.len() != m as usize {
            return Err(SketchError::InvalidState(
                "ProbMinHash component count differs from m".into(),
            ));
        }
        if sig.distinct == 0 && (sig.total_weight != 0 || sig.components.iter().any(|&c| c != 0)) {
            return Err(SketchError::InvalidState(
                "empty ProbMinHash with content".into(),
            ));
        }
        if sig.total_weight < sig.distinct {
            return Err(SketchError::InvalidState(
                "ProbMinHash total weight below distinct count".into(),
            ));
        }
        s.signature = Some(sig);
        Ok(s)
    }

    /// Number of components.
    pub fn m(&self) -> u32 {
        self.m
    }

    /// Add one occurrence of element hash `h`. Ignored (with the signature
    /// unchanged) once the sketch holds only a signature.
    pub fn add(&mut self, h: u64) {
        if self.signature.is_none() {
            *self.counts.entry(h).or_insert(0) += 1;
        }
    }

    /// Whether only the signature is held (decoded); such a sketch cannot
    /// take additions.
    pub fn is_sealed(&self) -> bool {
        self.signature.is_some()
    }

    /// The signature (computed from the aggregated weights when building).
    pub fn signature(&self) -> Signature {
        if let Some(s) = &self.signature {
            return s.clone();
        }
        let m = self.m as usize;
        let mut q = vec![f64::INFINITY; m];
        let mut z = vec![0u64; m];
        let mut tracker = MaxTracker::new(m);
        for (&d, &w) in &self.counts {
            let w = w as f64;
            let mut r = SplitMix64::new(d);
            let mut x = exp1(&mut r) / w;
            while x < tracker.max() {
                let j = ((u128::from(r.next()) * m as u128) >> 64) as usize;
                if x < q[j] {
                    q[j] = x;
                    z[j] = d;
                    tracker.set(j, x);
                }
                x += exp1(&mut r) / w;
            }
        }
        Signature {
            distinct: self.counts.len() as u64,
            total_weight: self.counts.values().sum(),
            components: z,
        }
    }

    /// Estimated probability Jaccard `matches / m` with standard error
    /// `sqrt(J (1 - J) / m)`; `None` if either set is empty.
    pub fn jaccard(&self, o: &Self) -> Result<Option<(f64, f64)>, SketchError> {
        if self.m != o.m {
            return Err(SketchError::Incompatible("ProbMinHash sizes differ".into()));
        }
        let (a, b) = (self.signature(), o.signature());
        if a.distinct == 0 || b.distinct == 0 {
            return Ok(None);
        }
        let k = a
            .components
            .iter()
            .zip(&b.components)
            .filter(|(x, y)| x == y)
            .count();
        let j = k as f64 / f64::from(self.m);
        Ok(Some((j, (j * (1.0 - j) / f64::from(self.m)).sqrt())))
    }
}

impl Sketch for ProbMinHash {
    fn algorithm(&self) -> &'static str {
        "probminhash"
    }
}

impl Mergeable for ProbMinHash {
    /// Always rejected: weights must be aggregated before the signature is
    /// computed (MEMO 16.4).
    fn merge(&mut self, _: &Self) -> Result<(), SketchError> {
        Err(SketchError::Incompatible(
            "ProbMinHash cannot be merged: weights must be aggregated over the whole input first"
                .into(),
        ))
    }
}
