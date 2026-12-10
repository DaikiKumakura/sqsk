//! SetSketch1 and SetSketch2 (O. Ertl, "SetSketch: Filling the Gap between
//! MinHash and HyperLogLog", PVLDB 14(11), 2021), implemented from the
//! paper's equations; no reference code was used (ADR-0013).
//!
//! - Registers: `K_i = max(0, min(q + 1, floor(1 - log_b x)))` maximised over
//!   the elements, where each element contributes the `m` smallest of `m`
//!   `Exp(a)` values, assigned to registers by sampling without replacement
//!   (Algorithm 1). SetSketch1 draws them independently (Eq. 7); SetSketch2
//!   draws the `j`-th from `Exp(a)` truncated to `[gamma_{j-1}, gamma_j)` with
//!   `gamma_j = log(1 + j/(m - j)) / a` (Eq. 8).
//! - The per-element random stream is SplitMix64 seeded with the element's
//!   64-bit hash: one draw for each value, then one for each register index
//!   (Lemire's multiply-shift range reduction over the remaining positions).
//! - Early termination when the register value `k` falls to the lower bound
//!   `K_low` (refreshed after `m` register increments) never changes the
//!   result: `k` is non-increasing in `j` and is the only quantity compared,
//!   so a sketch is a pure function of the element set and merge
//!   (register-wise max) is exact.
//! - Cardinality: Eq. 18 (Eq. 12 with corrections for registers at 0 and
//!   `q + 1`); relative standard error
//!   `sqrt(((b + 1) / (b - 1) * ln b - 1) / m)`.
//! - Joint estimation: maximum likelihood for the Jaccard similarity from
//!   `D+`, `D-`, `D0` with plug-in cardinalities (Section 3.2, Eq. 14).

#![forbid(unsafe_code)]

use sqsk_hash::SplitMix64;
use sqsk_types::{
    Cardinality, Estimate, EstimateStatus, InsertHash, Mergeable, Sketch, SketchError,
    relative_interval,
};

/// Smallest accepted base (the paper's recommended value).
pub const MIN_B: f64 = 1.001;

/// SetSketch variant.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Variant {
    /// Independent values (Eq. 7).
    One,
    /// Correlated values (Eq. 8).
    Two,
}

/// Parameters `(m, b, a, q)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Params {
    /// Number of registers, `1..=2^20`.
    pub m: u32,
    /// Base, `1.001 <= b <= 2`: the paper's estimators cover `b <= 2`, and the
    /// lower bound keeps the Eq. 18 series (about `ln(10^18) / ln b` terms)
    /// bounded for untrusted input.
    pub b: f64,
    /// Rate of the exponential distribution, `a > 0`.
    pub a: f64,
    /// Registers take values `0..=q + 1`; `q <= 65534`.
    pub q: u16,
}

impl Params {
    /// The paper's example configuration with `m` registers: `b = 1.001`,
    /// `a = 20`, `q = 2^16 - 2`.
    pub fn recommended(m: u32) -> Self {
        Self {
            m,
            b: 1.001,
            a: 20.0,
            q: 65534,
        }
    }

    fn validate(&self) -> Result<(), SketchError> {
        let bad = |m: String| Err(SketchError::InvalidParameter(m));
        if self.m == 0 || self.m > 1 << 20 {
            return bad(format!("m = {} outside 1..=2^20", self.m));
        }
        if !(self.b >= MIN_B && self.b <= 2.0) {
            return bad(format!("b = {} outside [{MIN_B}, 2]", self.b));
        }
        if !(self.a > 0.0 && self.a.is_finite()) {
            return bad(format!("a = {} must be positive and finite", self.a));
        }
        if self.q > 65534 {
            return bad(format!("q = {} above 65534", self.q));
        }
        Ok(())
    }
}

/// SetSketch.
#[derive(Debug, Clone)]
pub struct SetSketch {
    variant: Variant,
    p: Params,
    ln_b: f64,
    registers: Vec<u16>,
    k_low: u16,
    w: u32,
    perm: Vec<u32>,
    undo: Vec<(u32, u32)>,
}

impl PartialEq for SetSketch {
    fn eq(&self, o: &Self) -> bool {
        self.variant == o.variant && self.p == o.p && self.registers == o.registers
    }
}

impl SetSketch {
    /// New empty sketch.
    pub fn new(variant: Variant, p: Params) -> Result<Self, SketchError> {
        p.validate()?;
        Ok(Self {
            variant,
            p,
            ln_b: p.b.ln(),
            registers: vec![0; p.m as usize],
            k_low: 0,
            w: 0,
            perm: (0..p.m).collect(),
            undo: Vec::new(),
        })
    }

    /// Restore from registers (each `<= q + 1`).
    pub fn from_registers(
        variant: Variant,
        p: Params,
        registers: &[u16],
    ) -> Result<Self, SketchError> {
        let mut s = Self::new(variant, p)?;
        if registers.len() != p.m as usize {
            return Err(SketchError::InvalidState(
                "register count differs from m".into(),
            ));
        }
        if registers.iter().any(|&r| r > p.q + 1) {
            return Err(SketchError::InvalidState("register above q + 1".into()));
        }
        s.registers.copy_from_slice(registers);
        s.refresh_low();
        Ok(s)
    }

    /// Variant.
    pub fn variant(&self) -> Variant {
        self.variant
    }

    /// Parameters.
    pub fn params(&self) -> Params {
        self.p
    }

    /// Registers.
    pub fn registers(&self) -> &[u16] {
        &self.registers
    }

    fn refresh_low(&mut self) {
        self.k_low = self.registers.iter().copied().min().unwrap_or(0);
        self.w = 0;
    }

    /// Uniform in `(0, 1]`.
    fn open_unit(r: u64) -> f64 {
        ((r >> 11) + 1) as f64 * (1.0 / (1u64 << 53) as f64)
    }

    /// Insert an element given its 64-bit hash.
    pub fn add(&mut self, hash: u64) {
        let m = self.p.m as usize;
        let (a, mf) = (self.p.a, m as f64);
        let qmax = (self.p.q as f64) + 1.0;
        let mut rng = SplitMix64::new(hash);
        let mut x = 0.0f64;
        self.undo.clear();
        for j in 1..=m {
            x = match self.variant {
                Variant::One => x + (-Self::open_unit(rng.next()).ln() / a) / (m + 1 - j) as f64,
                Variant::Two => {
                    // Inverse CDF of Exp(a) on [gamma_{j-1}, gamma_j), where
                    // exp(-a gamma_j) = (m - j) / m.
                    let hi = (m - j + 1) as f64 / mf;
                    let lo = (m - j) as f64 / mf;
                    let u = (rng.next() >> 11) as f64 * (1.0 / (1u64 << 53) as f64);
                    -(hi - u * (hi - lo)).ln() / a
                }
            };
            let kf = (1.0 - x.ln() / self.ln_b).floor();
            let k = if kf.is_nan() {
                0
            } else {
                kf.clamp(0.0, qmax) as u16
            };
            if k <= self.k_low {
                break;
            }
            let rem = (m - j + 1) as u64;
            let r = j - 1 + ((u128::from(rng.next()) * u128::from(rem)) >> 64) as usize;
            self.perm.swap(j - 1, r);
            self.undo.push(((j - 1) as u32, r as u32));
            let i = self.perm[j - 1] as usize;
            if k > self.registers[i] {
                self.registers[i] = k;
                self.w += 1;
                if self.w >= self.p.m {
                    self.refresh_low();
                }
            }
        }
        // Restore the identity permutation so that every element samples
        // positions independently of the insertion history.
        for &(s, r) in self.undo.iter().rev() {
            self.perm.swap(s as usize, r as usize);
        }
    }

    fn b_pow_neg(&self, k: f64) -> f64 {
        (-k * self.ln_b).exp()
    }

    /// `sigma_b(x) = x + (b - 1) sum_{k>=1} b^{k-1} x^{b^k}` (Eq. 18).
    fn sigma(&self, x: f64) -> f64 {
        if x <= 0.0 {
            return 0.0;
        }
        if x >= 1.0 {
            return f64::INFINITY;
        }
        let (b, lx) = (self.p.b, x.ln());
        let (mut sum, mut bk1) = (0.0, 1.0); // bk1 = b^{k-1}
        loop {
            let e = bk1 * b * lx;
            if e < -745.0 {
                break;
            }
            sum += bk1 * e.exp();
            bk1 *= b;
        }
        x + (b - 1.0) * sum
    }

    /// `tau_b(x) = 1 - x + (b - 1) sum_{k>=0} b^{-k-1} (x^{b^{-k}} - 1)` (Eq. 18).
    fn tau(&self, x: f64) -> f64 {
        if x >= 1.0 {
            return 0.0;
        }
        if x <= 0.0 {
            return 0.0;
        }
        let (b, lx) = (self.p.b, x.ln());
        let (mut sum, mut bmk) = (0.0, 1.0); // bmk = b^{-k}
        while bmk > 1e-18 {
            sum += bmk / b * (bmk * lx).exp_m1();
            bmk /= b;
        }
        1.0 - x + (b - 1.0) * sum
    }

    /// Cardinality estimate (Eq. 18).
    pub fn estimate_value(&self) -> f64 {
        let (m, q) = (self.p.m as f64, self.p.q);
        let mut counts = vec![0u64; q as usize + 2];
        for &r in &self.registers {
            counts[r as usize] += 1;
        }
        let mut den = m * self.sigma(counts[0] as f64 / m);
        for (k, &c) in counts.iter().enumerate().take(q as usize + 1).skip(1) {
            if c > 0 {
                den += c as f64 * self.b_pow_neg(k as f64);
            }
        }
        den += m * self.b_pow_neg(q as f64) * self.tau(1.0 - counts[q as usize + 1] as f64 / m);
        let b = self.p.b;
        if den.is_infinite() {
            return 0.0;
        }
        if den <= 0.0 {
            return f64::INFINITY;
        }
        m * (1.0 - 1.0 / b) / (self.p.a * self.ln_b * den)
    }

    /// Asymptotic relative standard error of the cardinality estimate.
    pub fn relative_standard_error(&self) -> f64 {
        let b = self.p.b;
        (((b + 1.0) / (b - 1.0) * self.ln_b - 1.0) / self.p.m as f64).sqrt()
    }

    fn check_same(&self, o: &Self) -> Result<(), SketchError> {
        if self.variant != o.variant || self.p != o.p {
            return Err(SketchError::Incompatible(
                "SetSketch variant or parameters differ".into(),
            ));
        }
        Ok(())
    }

    /// Joint estimate of two sketches (Section 3.2).
    pub fn joint(&self, o: &Self) -> Result<Joint, SketchError> {
        self.check_same(o)?;
        let (nu, nv) = (self.estimate_value(), o.estimate_value());
        let (mut dp, mut dm, mut d0) = (0u64, 0u64, 0u64);
        for (x, y) in self.registers.iter().zip(&o.registers) {
            match x.cmp(y) {
                std::cmp::Ordering::Greater => dp += 1,
                std::cmp::Ordering::Less => dm += 1,
                std::cmp::Ordering::Equal => d0 += 1,
            }
        }
        let mut j = Joint {
            n_a: nu,
            n_b: nv,
            d_plus: dp,
            d_minus: dm,
            d_zero: d0,
            jaccard: None,
        };
        if !(nu > 0.0 && nv > 0.0 && nu.is_finite() && nv.is_finite()) {
            return Ok(j);
        }
        let (u, v) = (nu / (nu + nv), nv / (nu + nv));
        let b = self.p.b;
        let pb = |x: f64| -(1.0 - x * (b - 1.0) / b).ln() / self.ln_b;
        let term = |d: u64, p: f64| {
            if d == 0 {
                0.0
            } else if p > 0.0 {
                d as f64 * p.ln()
            } else {
                f64::NEG_INFINITY
            }
        };
        let ll = |jj: f64| {
            let (pp, pm) = (pb(u - v * jj), pb(v - u * jj));
            term(dp, pp) + term(dm, pm) + term(d0, 1.0 - pp - pm)
        };
        // The log-likelihood is concave on [0, min(u/v, v/u)] for b <= e.
        // A grid bracket first (robust where it is -inf near the edges), then
        // golden-section search inside the bracket.
        let jmax = (u / v).min(v / u);
        const GRID: usize = 64;
        let gx = |i: usize| jmax * i as f64 / GRID as f64;
        let ibest = (0..=GRID)
            .max_by(|&i, &k| {
                ll(gx(i))
                    .partial_cmp(&ll(gx(k)))
                    .unwrap_or(std::cmp::Ordering::Less)
            })
            .unwrap_or(0);
        let (mut lo, mut hi) = (gx(ibest.saturating_sub(1)), gx((ibest + 1).min(GRID)));
        let g = (5f64.sqrt() - 1.0) / 2.0;
        let (mut c, mut d) = (hi - g * (hi - lo), lo + g * (hi - lo));
        let (mut fc, mut fd) = (ll(c), ll(d));
        for _ in 0..200 {
            if fc < fd {
                lo = c;
                c = d;
                fc = fd;
                d = lo + g * (hi - lo);
                fd = ll(d);
            } else {
                hi = d;
                d = c;
                fd = fc;
                c = hi - g * (hi - lo);
                fc = ll(c);
            }
        }
        let mut best = 0.5 * (lo + hi);
        for edge in [0.0, jmax, gx(ibest)] {
            if ll(edge) > ll(best) {
                best = edge;
            }
        }
        j.jaccard = Some(best);
        Ok(j)
    }
}

/// Result of [`SetSketch::joint`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Joint {
    /// Cardinality estimate of the first set.
    pub n_a: f64,
    /// Cardinality estimate of the second set.
    pub n_b: f64,
    /// Registers where the first sketch is larger.
    pub d_plus: u64,
    /// Registers where the second sketch is larger.
    pub d_minus: u64,
    /// Equal registers.
    pub d_zero: u64,
    /// Maximum-likelihood Jaccard estimate; `None` if either set is empty.
    pub jaccard: Option<f64>,
}

impl Joint {
    /// `|A ∩ B| = J (n_a + n_b) / (1 + J)`.
    pub fn intersection(&self) -> Option<f64> {
        self.jaccard.map(|j| j * (self.n_a + self.n_b) / (1.0 + j))
    }
}

impl Sketch for SetSketch {
    fn algorithm(&self) -> &'static str {
        match self.variant {
            Variant::One => "setsketch1",
            Variant::Two => "setsketch2",
        }
    }
}

impl InsertHash for SetSketch {
    fn insert_hash(&mut self, hash: u64) {
        self.add(hash);
    }
}

impl Cardinality for SetSketch {
    fn estimate_cardinality(&self) -> Estimate {
        let n = self.estimate_value();
        let empty = self.registers.iter().all(|&r| r == 0);
        Estimate {
            value: Some(n),
            status: if empty {
                EstimateStatus::Empty
            } else {
                EstimateStatus::Ok
            },
            estimator: "setsketch-corrected",
            estimator_version: 1,
            uncertainty: (!empty && n.is_finite()).then(|| {
                relative_interval(
                    n,
                    self.relative_standard_error(),
                    0.95,
                    "setsketch-asymptotic",
                )
            }),
            iterations: None,
        }
    }
}

impl Mergeable for SetSketch {
    /// Register-wise maximum (requires identical variant and parameters).
    fn merge(&mut self, o: &Self) -> Result<(), SketchError> {
        self.check_same(o)?;
        for (x, &y) in self.registers.iter_mut().zip(&o.registers) {
            *x = (*x).max(y);
        }
        self.refresh_low();
        Ok(())
    }
}
