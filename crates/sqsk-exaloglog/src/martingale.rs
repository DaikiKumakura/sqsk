//! Martingale (HIP) estimation (paper section 3.3, Algorithm 4).
//!
//! Valid only for sketches built from a single stream: the estimator state is
//! not mergeable, so this type intentionally does not implement `Mergeable`.

use crate::estimate::alpha_contrib_scaled;
use crate::{ExaLogLog, ExaLogLogConfig, updated_register};
use sqsk_types::{Cardinality, Estimate, EstimateStatus, InsertHash, Sketch, relative_interval};

/// ExaLogLog sketch with an attached martingale estimator.
#[derive(Debug, Clone)]
pub struct MartingaleExaLogLog {
    cfg: ExaLogLogConfig,
    regs: Vec<u64>,
    estimate: f64,
    /// State change probability times 2^64 (exact integer arithmetic).
    change_prob_scaled: u128,
}

impl MartingaleExaLogLog {
    /// New empty sketch.
    pub fn new(cfg: ExaLogLogConfig) -> Self {
        Self {
            cfg,
            regs: vec![0; cfg.register_count()],
            estimate: 0.0,
            change_prob_scaled: 1u128 << 64,
        }
    }

    /// `mu(r) * 2^64`: probability that register `r` changes with a new element.
    fn mu_scaled(&self, r: u64) -> u128 {
        let cfg = &self.cfg;
        let q = 64 - u32::from(cfg.p);
        let d = u64::from(cfg.d);
        let u = r >> d;
        let mut acc = alpha_contrib_scaled(cfg, u);
        if u >= 2 {
            for v in 1.max(u.saturating_sub(d))..u {
                if r & (1u64 << (d + v - u)) == 0 {
                    acc += 1u128 << (q - cfg.phi(v));
                }
            }
        }
        // mu = acc / (m 2^(64-p)) = acc / 2^64.
        acc
    }

    /// Insert a 64-bit hash.
    pub fn add(&mut self, hash: u64) {
        let (idx, new) = updated_register(&self.cfg, &self.regs, hash);
        let old = self.regs[idx];
        if new != old {
            self.estimate += 2f64.powi(64) / self.change_prob_scaled as f64;
            self.change_prob_scaled -= self.mu_scaled(old) - self.mu_scaled(new);
            self.regs[idx] = new;
        }
    }

    /// The underlying (mergeable) ExaLogLog state.
    pub fn sketch(&self) -> ExaLogLog {
        ExaLogLog::from_registers(self.cfg, self.regs.clone()).expect("valid by construction")
    }

    /// Current state change probability.
    pub fn state_change_probability(&self) -> f64 {
        self.change_prob_scaled as f64 * 2f64.powi(-64)
    }

    /// Theoretical asymptotic RSE of the martingale estimator (MVP from paper section 2.1).
    pub fn theoretical_rse(&self) -> f64 {
        let b = 2f64.powf(2f64.powi(-i32::from(self.cfg.t())));
        let shift = b.powi(-i32::from(self.cfg.d())) / (b - 1.0);
        (b.ln() / 2.0 * (1.0 + shift) / self.cfg.register_count() as f64).sqrt()
    }
}

impl Sketch for MartingaleExaLogLog {
    fn algorithm(&self) -> &'static str {
        "exaloglog"
    }
}

impl InsertHash for MartingaleExaLogLog {
    fn insert_hash(&mut self, hash: u64) {
        self.add(hash);
    }
}

impl Cardinality for MartingaleExaLogLog {
    fn estimate_cardinality(&self) -> Estimate {
        let empty = self.estimate == 0.0;
        Estimate {
            value: Some(self.estimate),
            status: if empty {
                EstimateStatus::Empty
            } else {
                EstimateStatus::Ok
            },
            estimator: "exaloglog-martingale",
            estimator_version: 1,
            uncertainty: (!empty).then(|| {
                relative_interval(
                    self.estimate,
                    self.theoretical_rse(),
                    0.95,
                    "asymptotic-theoretical-rse",
                )
            }),
            iterations: None,
        }
    }
}
