//! UltraLogLog with 8-bit registers.
//!
//! Implemented from O. Ertl, "UltraLogLog: A Practical and More
//! Space-Efficient Alternative to HyperLogLog for Approximate Distinct
//! Counting", PVLDB 17(7), 2024 (arXiv:2308.16862). The register layout,
//! merge and downsize follow hash4j 0.20.0 exactly. hash4j is used as the
//! parity reference; the FGRA constant tables are taken from it (Apache-2.0,
//! see NOTICE).
//!
//! Register: the top `p` bits of the hash select the register. A register
//! stores the largest update value `u` (as `r >> 2 = u + p - 2`) and whether
//! `u - 1` and `u - 2` were also seen (bits 1 and 0). Up to the order of the
//! hash bits this is ExaLogLog with `t = 0, d = 2`, so the ML estimate reuses
//! the ExaLogLog likelihood solver.

#![forbid(unsafe_code)]

mod tables;

use sqsk_exaloglog::{ExaLogLogConfig, MlCoefficients, bias_correction_constant, solve_ml};
use sqsk_types::{
    Cardinality, Estimate, EstimateStatus, InsertHash, Mergeable, Sketch, SketchError,
    relative_interval,
};

/// Smallest supported precision.
pub const MIN_P: u8 = 3;
/// Largest supported precision.
pub const MAX_P: u8 = 26;

/// UltraLogLog sketch.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UltraLogLog {
    p: u8,
    regs: Vec<u8>,
}

fn unpack(r: u8) -> u64 {
    (4u64 | u64::from(r & 3)).wrapping_shl(u32::from(r >> 2).wrapping_sub(2))
}

fn pack(hash_prefix: u64) -> u8 {
    let nlz = hash_prefix.leading_zeros() + 1;
    let hi = (nlz.wrapping_neg() << 2) as u8;
    hi | (hash_prefix.wrapping_shl(nlz) >> 62) as u8
}

impl UltraLogLog {
    /// New empty sketch with precision `p` (`m = 2^p` registers of one byte).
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

    /// Registers (the serialized state).
    pub fn registers(&self) -> &[u8] {
        &self.regs
    }

    /// Restore from registers, validating every register state.
    pub fn from_registers(p: u8, regs: &[u8]) -> Result<Self, SketchError> {
        let mut s = Self::new(p)?;
        if regs.len() != s.regs.len() {
            return Err(SketchError::InvalidState("register count mismatch".into()));
        }
        let low = p - 1;
        for &r in regs {
            let u = r >> 2;
            let ok = r == 0 || (u >= low && (u > low || r & 3 == 0) && (u > p || r & 1 == 0));
            if !ok {
                return Err(SketchError::InvalidState(format!(
                    "register value {r} impossible for p = {p}"
                )));
            }
        }
        s.regs.copy_from_slice(regs);
        Ok(s)
    }

    /// Insert a 64-bit hash.
    pub fn add(&mut self, hash: u64) {
        let q = 64 - u32::from(self.p);
        let idx = (hash >> q) as usize;
        let nlz = (!((!hash) << self.p)).leading_zeros();
        let prefix = unpack(self.regs[idx]) | 1u64 << (nlz + u32::from(self.p) - 1);
        self.regs[idx] = pack(prefix);
    }

    /// Whether no element was inserted.
    pub fn is_empty(&self) -> bool {
        self.regs.iter().all(|&r| r == 0)
    }

    /// Fold `other` (precision >= self) into self, as hash4j `add(UltraLogLog)`.
    fn absorb(&mut self, other: &Self) {
        debug_assert!(other.p >= self.p);
        if other.p == self.p {
            for (a, &b) in self.regs.iter_mut().zip(&other.regs) {
                if b != 0 {
                    *a = pack(unpack(*a) | unpack(b));
                }
            }
            return;
        }
        let k_upper = 1u64 << (other.p - self.p);
        let mut j = 0usize;
        for r in self.regs.iter_mut() {
            let mut prefix = unpack(*r) | unpack(other.regs[j]);
            j += 1;
            for k in 1..k_upper {
                if other.regs[j] != 0 {
                    // hash4j relies on Java's shift semantics (amount mod 64):
                    // the amount is always >= 64 here.
                    prefix |= 1u64.wrapping_shl(k.leading_zeros() + u32::from(other.p) - 1);
                }
                j += 1;
            }
            if prefix != 0 {
                *r = pack(prefix);
            }
        }
    }

    /// Lossless reduction to precision `p2 <= p` (equals direct sketching at `p2`).
    pub fn reduce(&self, p2: u8) -> Result<Self, SketchError> {
        if p2 > self.p {
            return Err(SketchError::InvalidParameter(
                "cannot increase precision".into(),
            ));
        }
        let mut s = Self::new(p2)?;
        s.absorb(self);
        Ok(s)
    }

    /// Registers as ExaLogLog(t = 0, d = 2) registers (`u << 2 | history`).
    fn as_exaloglog_registers(&self) -> Vec<u64> {
        let off = u64::from(self.p) - 2;
        self.regs
            .iter()
            .map(|&r| {
                if r == 0 {
                    0
                } else {
                    ((u64::from(r >> 2) - off) << 2) | u64::from(r & 3)
                }
            })
            .collect()
    }

    /// Maximum-likelihood estimate with first-order bias correction.
    pub fn estimate_ml(&self) -> Estimate {
        let cfg = ExaLogLogConfig::new(0, 2, self.p).expect("valid for p <= 26");
        let co = MlCoefficients::from_registers(&cfg, &self.as_exaloglog_registers());
        let m = self.regs.len() as f64;
        let mut est = base_estimate("ultraloglog-ml-bias-corrected");
        match solve_ml(m, &co) {
            Err(EstimateStatus::Empty) => {
                est.status = EstimateStatus::Empty;
                est.value = Some(0.0);
            }
            Err(s) => est.status = s,
            Ok((n, it, converged)) => {
                est.iterations = Some(it);
                if converged {
                    let n = n / (1.0 + bias_correction_constant(0, 2) / m);
                    est.value = Some(n);
                    est.uncertainty = Some(relative_interval(
                        n,
                        ML_INV_SQRT_FISHER / m.sqrt(),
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

    /// Optimal further-generalized-remaining-area (FGRA) estimate, the
    /// default of hash4j. Asymptotic RSE `sqrt(0.6119 / m)`.
    pub fn estimate_fgra(&self) -> Estimate {
        let mut est = base_estimate("ultraloglog-fgra");
        if self.is_empty() {
            est.status = EstimateStatus::Empty;
            est.value = Some(0.0);
            return est;
        }
        let n = fgra(self.p, &self.regs);
        est.value = Some(n);
        est.uncertainty = Some(relative_interval(
            n,
            (FGRA_V / self.regs.len() as f64).sqrt(),
            0.95,
            "asymptotic-theoretical-rse",
        ));
        est
    }
}

const ML_INV_SQRT_FISHER: f64 = 0.760_862_100_272_518_2;
const ETA_0: f64 = 4.663_135_422_063_788;
const ETA_1: f64 = 2.137_850_213_795_852_4;
const ETA_2: f64 = 2.781_144_650_979_996;
const ETA_3: f64 = 0.982_408_254_515_371_5;
const TAU: f64 = 0.819_491_137_591_089_7;
const FGRA_V: f64 = 0.611_893_149_697_843_7;

struct Fgra {
    pow_2_tau: f64,
    pow_2_m_tau: f64,
    pow_4_m_tau: f64,
    eta_x: f64,
    eta23x: f64,
    eta13x: f64,
    eta3012xx: f64,
}

impl Fgra {
    fn new() -> Self {
        let eta_x = ETA_0 - ETA_1 - ETA_2 + ETA_3;
        Self {
            pow_2_tau: 2f64.powf(TAU),
            pow_2_m_tau: 2f64.powf(-TAU),
            pow_4_m_tau: 4f64.powf(-TAU),
            eta_x,
            eta23x: (ETA_2 - ETA_3) / eta_x,
            eta13x: (ETA_1 - ETA_3) / eta_x,
            eta3012xx: (ETA_3 * ETA_0 - ETA_1 * ETA_2) / (eta_x * eta_x),
        }
    }

    fn psi_prime(&self, z: f64, z2: f64) -> f64 {
        (z + self.eta23x) * (z2 + self.eta13x) + self.eta3012xx
    }

    fn sigma(&self, z: f64) -> f64 {
        if z <= 0.0 {
            return ETA_3;
        }
        if z >= 1.0 {
            return f64::INFINITY;
        }
        let mut pow_z = z;
        let mut next = pow_z * pow_z;
        let mut s = 0.0;
        let mut pow_tau = self.eta_x;
        loop {
            let old = s;
            let next_next = next * next;
            s += pow_tau * (pow_z - next) * self.psi_prime(next, next_next);
            if s <= old || s.is_nan() {
                return s / z;
            }
            pow_z = next;
            next = next_next;
            pow_tau *= self.pow_2_tau;
        }
    }

    fn phi(&self, z: f64, z2: f64) -> f64 {
        if z <= 0.0 {
            return 0.0;
        }
        if z >= 1.0 {
            return ETA_0 / (self.pow_2_tau * (2.0 * self.pow_2_tau - 1.0));
        }
        let mut prev = z2;
        let mut pow_z = z;
        let mut next = pow_z.sqrt();
        let mut p = self.eta_x * (self.pow_4_m_tau / (2.0 - self.pow_2_m_tau)) / (1.0 + next);
        let mut ps = self.psi_prime(pow_z, prev);
        let mut s = next * (ps + ps) * p;
        loop {
            prev = pow_z;
            pow_z = next;
            let old = s;
            next = pow_z.sqrt();
            let next_ps = self.psi_prime(pow_z, prev);
            p *= self.pow_2_m_tau / (1.0 + next);
            s += next * ((next_ps + next_ps) - (pow_z + next) * ps) * p;
            if s <= old || s.is_nan() {
                return s;
            }
            ps = next_ps;
        }
    }
}

fn small_range(c0: i64, c4: i64, c8: i64, c10: i64, m: i64) -> f64 {
    let alpha = m + 3 * (c0 + c4 + c8 + c10);
    let beta = m - c0 - c4;
    let gamma = 4 * c0 + 2 * c4 + 3 * c8 + c10;
    let quad =
        (((beta * beta + 4 * alpha * gamma) as f64).sqrt() - beta as f64) / (2 * alpha) as f64;
    let root = quad * quad;
    root * root
}

fn large_range(w0: i64, w1: i64, w2: i64, w3: i64, m: i64) -> f64 {
    let alpha = m + 3 * (w0 + w1 + w2 + w3);
    let beta = w0 + w1 + 2 * (w2 + w3);
    let gamma = m + 2 * w0 + w2 - w3;
    ((((beta * beta + 4 * alpha * gamma) as f64).sqrt() - beta as f64) / (2 * alpha) as f64).sqrt()
}

fn fgra(p: u8, regs: &[u8]) -> f64 {
    let f = Fgra::new();
    let m = regs.len() as i64;
    let (mut c0, mut c4, mut c8, mut c10) = (0i64, 0i64, 0i64, 0i64);
    let (mut w0, mut w1, mut w2, mut w3) = (0i64, 0i64, 0i64, 0i64);
    let mut sum = 0.0;
    let off = (i32::from(p) << 2) + 4;
    for &reg in regs {
        let r = i32::from(reg);
        let r2 = r - off;
        if r2 < 0 {
            match r2 {
                -8 => c4 += 1,
                -4 => c8 += 1,
                -2 => c10 += 1,
                x if x < -8 => c0 += 1,
                _ => {}
            }
        } else if r < 252 {
            sum += tables::REGISTER_CONTRIBUTIONS[r2 as usize];
        } else {
            match r {
                252 => w0 += 1,
                253 => w1 += 1,
                254 => w2 += 1,
                _ => w3 += 1,
            }
        }
    }
    if c0 > 0 || c4 > 0 || c8 > 0 || c10 > 0 {
        let z = small_range(c0, c4, c8, c10, m);
        if c0 > 0 {
            sum += c0 as f64 * f.sigma(z);
        }
        if c4 > 0 {
            sum += c4 as f64 * f.pow_2_m_tau * f.eta_x * f.psi_prime(z, z * z);
        }
        if c8 > 0 {
            sum += c8 as f64 * (z * f.pow_4_m_tau * (ETA_0 - ETA_1) + f.pow_4_m_tau * ETA_1);
        }
        if c10 > 0 {
            sum += c10 as f64 * (z * f.pow_4_m_tau * (ETA_2 - ETA_3) + f.pow_4_m_tau * ETA_3);
        }
    }
    if w0 > 0 || w1 > 0 || w2 > 0 || w3 > 0 {
        let z = large_range(w0, w1, w2, w3, m);
        let root = z.sqrt();
        let (w0f, w1f, w2f, w3f) = (w0 as f64, w1 as f64, w2 as f64, w3 as f64);
        let mut s = f.phi(root, z) * (w0f + w1f + w2f + w3f);
        s += z * (1.0 + root) * (w0f * ETA_0 + w1f * ETA_1 + w2f * ETA_2 + w3f * ETA_3);
        s += root
            * ((w0f + w1f) * (z * f.pow_2_m_tau * (ETA_0 - ETA_2) + f.pow_2_m_tau * ETA_2)
                + (w2f + w3f) * (z * f.pow_2_m_tau * (ETA_1 - ETA_3) + f.pow_2_m_tau * ETA_3));
        sum += s * f.pow_2_m_tau.powi(65 - i32::from(p)) / ((1.0 + root) * (1.0 + z));
    }
    tables::ESTIMATION_FACTORS[usize::from(p - MIN_P)] * sum.powf(-1.0 / TAU)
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

impl Sketch for UltraLogLog {
    fn algorithm(&self) -> &'static str {
        "ultraloglog"
    }
}

impl InsertHash for UltraLogLog {
    fn insert_hash(&mut self, hash: u64) {
        self.add(hash);
    }
}

impl Cardinality for UltraLogLog {
    fn estimate_cardinality(&self) -> Estimate {
        self.estimate_ml()
    }
}

impl Mergeable for UltraLogLog {
    /// Union; differing precisions are reduced to the smaller one.
    fn merge(&mut self, other: &Self) -> Result<(), SketchError> {
        if other.p >= self.p {
            self.absorb(other);
        } else {
            let mut s = other.clone();
            s.absorb(self);
            *self = s;
        }
        Ok(())
    }
}
