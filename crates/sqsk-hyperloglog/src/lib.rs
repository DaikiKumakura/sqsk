//! HyperLogLog with 6-bit registers.
//!
//! Register mapping (compatible with hash4j's `HyperLogLog`): the top `p`
//! bits of the 64-bit hash select the register and the register value is
//! `nlz(hash << p | (2^p - 1)) + 1`, in `1 ..= 65 - p`.
//!
//! Estimators, implemented from O. Ertl, "New cardinality estimation
//! algorithms for HyperLogLog sketches", arXiv:1702.01284:
//! the improved raw estimator (eq. 32, Algorithm 6) and maximum likelihood.
//! HyperLogLog is ExaLogLog with t = 0 and d = 0 up to the order of hash bits,
//! so the ML estimate reuses the ExaLogLog likelihood solver.

#![forbid(unsafe_code)]

use sqsk_exaloglog::{ExaLogLogConfig, MlCoefficients, bias_correction_constant, solve_ml};
use sqsk_types::{
    Cardinality, Estimate, EstimateStatus, InsertHash, Mergeable, Sketch, SketchError,
    relative_interval,
};

/// Smallest supported precision.
pub const MIN_P: u8 = 3;
/// Largest supported precision.
pub const MAX_P: u8 = 26;

/// HyperLogLog sketch.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HyperLogLog {
    p: u8,
    regs: Vec<u8>,
}

impl HyperLogLog {
    /// New empty sketch with precision `p` (`m = 2^p` registers).
    pub fn new(p: u8) -> Result<Self, SketchError> {
        if !(MIN_P..=MAX_P).contains(&p) {
            return Err(SketchError::InvalidParameter(format!(
                "p = {p} outside {MIN_P}..={MAX_P}"
            )));
        }
        Ok(Self {
            p,
            regs: vec![0; 1 << p],
        })
    }

    /// Precision.
    pub fn p(&self) -> u8 {
        self.p
    }

    /// Registers.
    pub fn registers(&self) -> &[u8] {
        &self.regs
    }

    /// Largest register value `65 - p`.
    pub fn max_register_value(&self) -> u8 {
        65 - self.p
    }

    /// Insert a 64-bit hash.
    pub fn add(&mut self, hash: u64) {
        let p = u32::from(self.p);
        let idx = (hash >> (64 - p)) as usize;
        let v = ((hash << p) | ((1u64 << p) - 1)).leading_zeros() as u8 + 1;
        if v > self.regs[idx] {
            self.regs[idx] = v;
        }
    }

    /// Restore from registers (validated).
    pub fn from_registers(p: u8, regs: Vec<u8>) -> Result<Self, SketchError> {
        let s = Self::new(p)?;
        if regs.len() != s.regs.len() {
            return Err(SketchError::InvalidState(format!(
                "expected {} registers, got {}",
                s.regs.len(),
                regs.len()
            )));
        }
        if let Some((i, &v)) = regs.iter().enumerate().find(|(_, v)| **v > 65 - p) {
            return Err(SketchError::InvalidState(format!(
                "register {i} value {v} > {}",
                65 - p
            )));
        }
        Ok(Self { p, regs })
    }

    /// Pack into 6-bit little-endian bit array (`ceil(6 m / 8)` bytes).
    pub fn to_packed_bytes(&self) -> Vec<u8> {
        let mut out = vec![0u8; (self.regs.len() * 6).div_ceil(8)];
        for (i, &r) in self.regs.iter().enumerate() {
            let bit = i * 6;
            let word = u16::from(r) << (bit % 8);
            out[bit / 8] |= word as u8;
            if bit % 8 > 2 {
                out[bit / 8 + 1] |= (word >> 8) as u8;
            }
        }
        out
    }

    /// Restore from [`Self::to_packed_bytes`] output.
    pub fn from_packed_bytes(p: u8, bytes: &[u8]) -> Result<Self, SketchError> {
        let m = 1usize << p;
        if bytes.len() != (m * 6).div_ceil(8) {
            return Err(SketchError::InvalidState("packed length mismatch".into()));
        }
        let used = m * 6;
        if !used.is_multiple_of(8) && (bytes[bytes.len() - 1] >> (used % 8)) != 0 {
            return Err(SketchError::InvalidState("nonzero padding bits".into()));
        }
        let regs = (0..m)
            .map(|i| {
                let bit = i * 6;
                let lo = u16::from(bytes[bit / 8]);
                let hi = if bit / 8 + 1 < bytes.len() {
                    u16::from(bytes[bit / 8 + 1])
                } else {
                    0
                };
                (((hi << 8 | lo) >> (bit % 8)) & 63) as u8
            })
            .collect();
        Self::from_registers(p, regs)
    }

    /// Reduce precision to `p2 <= p`. Lossless with this register mapping:
    /// the result equals sketching the same data directly with precision `p2`.
    pub fn reduce(&self, p2: u8) -> Result<Self, SketchError> {
        if p2 > self.p {
            return Err(SketchError::InvalidParameter(
                "cannot increase precision".into(),
            ));
        }
        let mut out = Self::new(p2)?;
        let shift = self.p - p2;
        for (i, &r) in self.regs.iter().enumerate() {
            if r == 0 {
                continue;
            }
            let j = i >> shift;
            let sub = i & ((1usize << shift) - 1);
            // The dropped index bits become the leading bits of the rank part.
            let v = if sub == 0 {
                r + shift
            } else {
                (shift - (usize::BITS - sub.leading_zeros()) as u8) + 1
            };
            out.regs[j] = out.regs[j].max(v);
        }
        Ok(out)
    }

    /// Multiplicity vector `C_0 ..= C_{q+1}` with `q = 64 - p`.
    pub fn multiplicities(&self) -> Vec<u64> {
        let mut c = vec![0u64; 66 - self.p as usize];
        for &r in &self.regs {
            c[r as usize] += 1;
        }
        c
    }

    /// Ertl's improved raw estimator (eq. 32).
    pub fn estimate_improved_raw(&self) -> Estimate {
        let m = self.regs.len() as f64;
        let c = self.multiplicities();
        let q = 64 - self.p as usize;
        let mut est = base_estimate("hyperloglog-improved-raw");
        if c[0] == self.regs.len() as u64 {
            est.status = EstimateStatus::Empty;
            est.value = Some(0.0);
            return est;
        }
        let mut z = m * tau(1.0 - c[q + 1] as f64 / m);
        for k in (1..=q).rev() {
            z = 0.5 * (z + c[k] as f64);
        }
        z += m * sigma(c[0] as f64 / m);
        if z == 0.0 {
            est.status = EstimateStatus::Saturated;
            return est;
        }
        let n = m * m / (2.0 * std::f64::consts::LN_2) / z;
        est.value = Some(n);
        est.uncertainty = Some(relative_interval(
            n,
            self.theoretical_rse(),
            0.95,
            "asymptotic-theoretical-rse",
        ));
        est
    }

    /// Maximum-likelihood estimate (Poisson model, solver shared with
    /// ExaLogLog) with the first-order bias correction `n / (1 + c/m)`,
    /// `c = bias_correction_constant(0, 0)` (about 1.0101).
    pub fn estimate_ml(&self) -> Estimate {
        let cfg = ExaLogLogConfig::new(0, 0, self.p).expect("valid for p <= 26");
        let regs: Vec<u64> = self.regs.iter().map(|&r| u64::from(r)).collect();
        let co = MlCoefficients::from_registers(&cfg, &regs);
        let mut est = base_estimate("hyperloglog-ml-bias-corrected");
        let m = self.regs.len() as f64;
        match solve_ml(self.regs.len() as f64, &co) {
            Err(EstimateStatus::Empty) => {
                est.status = EstimateStatus::Empty;
                est.value = Some(0.0);
            }
            Err(s) => est.status = s,
            Ok((n, it, converged)) => {
                est.iterations = Some(it);
                if converged {
                    let n = n / (1.0 + bias_correction_constant(0, 0) / m);
                    est.value = Some(n);
                    est.uncertainty = Some(relative_interval(
                        n,
                        self.theoretical_rse(),
                        0.95,
                        "asymptotic-theoretical-rse",
                    ));
                } else {
                    est.status = EstimateStatus::NotConverged;
                }
            }
        }
        est
    }

    /// Asymptotic RSE `sqrt(3 ln 2 - 1) / sqrt(m)` of efficient estimators.
    pub fn theoretical_rse(&self) -> f64 {
        (3.0 * std::f64::consts::LN_2 - 1.0).sqrt() / (self.regs.len() as f64).sqrt()
    }
}

fn base_estimate(name: &'static str) -> Estimate {
    Estimate {
        value: None,
        status: EstimateStatus::Ok,
        estimator: name,
        estimator_version: 1,
        uncertainty: None,
        iterations: None,
    }
}

/// sigma(x) = x + sum_{k>=1} x^(2^k) 2^(k-1) (eq. 33); infinite at x = 1.
pub fn sigma(mut x: f64) -> f64 {
    if x == 1.0 {
        return f64::INFINITY;
    }
    let mut y = 1.0;
    let mut z = x;
    loop {
        x *= x;
        let old = z;
        z += x * y;
        y += y;
        if z == old {
            return z;
        }
    }
}

/// tau(x) = (1/3)(1 - x - sum_{k>=1} (1 - x^(2^-k))^2 2^-k) (eq. 35).
pub fn tau(mut x: f64) -> f64 {
    if x == 0.0 || x == 1.0 {
        return 0.0;
    }
    let mut y = 1.0;
    let mut z = 1.0 - x;
    loop {
        x = x.sqrt();
        let old = z;
        y *= 0.5;
        z -= (1.0 - x).powi(2) * y;
        if z == old {
            return z / 3.0;
        }
    }
}

impl Sketch for HyperLogLog {
    fn algorithm(&self) -> &'static str {
        "hyperloglog"
    }
}

impl InsertHash for HyperLogLog {
    fn insert_hash(&mut self, hash: u64) {
        self.add(hash);
    }
}

impl Cardinality for HyperLogLog {
    fn estimate_cardinality(&self) -> Estimate {
        self.estimate_ml()
    }
}

impl Mergeable for HyperLogLog {
    /// Register-wise maximum; differing precisions are reduced to the smaller one.
    fn merge(&mut self, other: &Self) -> Result<(), SketchError> {
        let p = self.p.min(other.p);
        let mine = if self.p == p {
            self.clone()
        } else {
            self.reduce(p)?
        };
        let theirs = if other.p == p {
            other.clone()
        } else {
            other.reduce(p)?
        };
        self.p = p;
        self.regs = mine
            .regs
            .iter()
            .zip(&theirs.regs)
            .map(|(a, b)| *a.max(b))
            .collect();
        Ok(())
    }
}
