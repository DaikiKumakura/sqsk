//! Maximum-likelihood estimation (paper section 3.2 and appendix A).

use crate::ExaLogLogConfig;
use sqsk_types::math::hurwitz_zeta;
use sqsk_types::{Estimate, EstimateStatus, relative_interval};

/// Version of the ML estimator implementation.
pub const ML_ESTIMATOR_VERSION: u32 = 1;

/// Coefficients of the log-likelihood
/// `ln L = -(n/m) alpha + sum_u beta_u ln(1 - exp(-n / (m 2^u)))` (eq. 13).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MlCoefficients {
    /// `alpha * 2^(64 - p)`, an exact integer.
    pub alpha_scaled: u128,
    /// `beta_u` indexed by `u` in `t+1 ..= 64-p`.
    pub beta: Vec<u64>,
    p: u8,
}

/// `alpha(u) * 2^(64-p)` for a maximum update value `u` (eq. 11), exact.
pub(crate) fn alpha_contrib_scaled(cfg: &ExaLogLogConfig, u: u64) -> u128 {
    let q = 64 - u32::from(cfg.p);
    if u == 0 {
        return 1u128 << q;
    }
    let phi = cfg.phi(u);
    let t = u64::from(cfg.t);
    let numerator = ((1 - t as i64 + i64::from(phi)) << t) - u as i64;
    debug_assert!(numerator >= 0);
    (numerator as u128) << (q - phi)
}

impl MlCoefficients {
    /// Coefficients from raw parts: `alpha * 2^(64-p)`, `beta` (length 65).
    pub fn from_parts(alpha_scaled: u128, beta: Vec<u64>, p: u8) -> Self {
        assert_eq!(beta.len(), 65, "beta must have 65 entries");
        Self {
            alpha_scaled,
            beta,
            p,
        }
    }

    /// Algorithm 3: accumulate coefficients over all registers.
    pub fn from_registers(cfg: &ExaLogLogConfig, regs: &[u64]) -> Self {
        Self::from_nonzero(cfg, regs.iter().copied().filter(|&r| r != 0), regs.len())
    }

    /// Coefficients from the nonzero registers only; the remaining
    /// `register_count - nonzero` registers are in the initial state. This
    /// lets sparse sketches be estimated without allocating all registers.
    pub fn from_nonzero(
        cfg: &ExaLogLogConfig,
        nonzero: impl IntoIterator<Item = u64>,
        register_count: usize,
    ) -> Self {
        let q = 64 - u32::from(cfg.p);
        let d = u64::from(cfg.d);
        let mut alpha: u128 = 0;
        let mut beta = vec![0u64; 65];
        let mut seen = 0usize;
        for r in nonzero {
            seen += 1;
            let u = r >> d;
            alpha += alpha_contrib_scaled(cfg, u);
            if u >= 1 {
                beta[cfg.phi(u) as usize] += 1;
                if u >= 2 {
                    let lo = 1.max(u.saturating_sub(d));
                    for v in lo..u {
                        let j = cfg.phi(v);
                        if r & (1u64 << (d - u + v)) == 0 {
                            alpha += 1u128 << (q - j);
                        } else {
                            beta[j as usize] += 1;
                        }
                    }
                }
            }
        }
        alpha += (register_count - seen) as u128 * alpha_contrib_scaled(cfg, 0);
        Self {
            alpha_scaled: alpha,
            beta,
            p: cfg.p,
        }
    }
}

/// Solve the ML equation for `m` registers; returns
/// `(n_hat_ml, iterations, converged)`, or the status for the empty and
/// saturated cases. The solver is shared by every sketch whose likelihood has
/// the shape of eq. 13 (e.g. HyperLogLog, which is ELL with t = 0, d = 0).
pub fn solve_ml(m: f64, coeffs: &MlCoefficients) -> Result<(f64, u32, bool), EstimateStatus> {
    let umin = coeffs.beta.iter().position(|&b| b > 0);
    let Some(umin) = umin else {
        return Err(EstimateStatus::Empty);
    };
    if coeffs.alpha_scaled == 0 {
        return Err(EstimateStatus::Saturated);
    }
    let umax = coeffs.beta.iter().rposition(|&b| b > 0).expect("nonempty");
    let alpha = coeffs.alpha_scaled as f64 * 2f64.powi(-(64 - i32::from(coeffs.p)));
    let alpha_c = alpha * 2f64.powi(umax as i32);
    // Starting point (eq. 27).
    let mut bsum = 0.0;
    let mut bpow = 0.0;
    for (u, &b) in coeffs.beta.iter().enumerate().take(umax + 1).skip(umin) {
        let b = b as f64;
        bsum += b;
        bpow += b * 2f64.powi((umax - u) as i32);
    }
    let mut x = ((bpow / alpha_c).ln_1p() * bsum / bpow).exp_m1();
    let mut iterations = 0;
    let mut converged = false;
    while iterations < 1000 {
        iterations += 1;
        // A(x) and B(x) (eqs. 15 and 28) with the y-recursion (eq. 18).
        let mut a = coeffs.beta[umax] as f64;
        let mut bb = 0.0;
        let mut y = x;
        let mut f = 1.0;
        let mut g = 1.0;
        for j in 1..=(umax - umin) {
            if !y.is_finite() {
                break;
            }
            f *= 2.0 / (2.0 + y);
            g *= 2.0 * (1.0 + y) / (2.0 + y);
            y *= 2.0 + y;
            let b = coeffs.beta[umax - j] as f64;
            a += b * f;
            bb += b * f * (g - 1.0);
        }
        let ax = alpha_c * x;
        let x_new = x * (1.0 + (a - ax) / (bb + ax));
        if !x_new.is_finite() {
            break;
        }
        if x_new <= x * (1.0 + 1e-15) {
            x = x_new.max(x);
            converged = true;
            break;
        }
        x = x_new;
    }
    Ok((
        m * 2f64.powi(umax as i32) * x.ln_1p(),
        iterations,
        converged,
    ))
}

/// Base `b = 2^(2^-t)` and `1 + b^-d / (b - 1)`.
fn base_and_shift(t: u8, d: u8) -> (f64, f64) {
    let b = 2f64.powf(2f64.powi(-i32::from(t)));
    (b, 1.0 + b.powi(-i32::from(d)) / (b - 1.0))
}

/// Theoretical memory-variance product for ML estimation (eq. 1) with
/// `q = 6 + t` bits for the maximum update value.
pub fn mvp_ml(t: u8, d: u8) -> f64 {
    let (b, a) = base_and_shift(t, d);
    (6.0 + f64::from(t) + f64::from(d)) * b.ln() / hurwitz_zeta(2.0, a)
}

/// Asymptotic theoretical relative standard error `sqrt(MVP / (bits per register * m))`.
pub fn theoretical_rse(cfg: &ExaLogLogConfig) -> f64 {
    (mvp_ml(cfg.t(), cfg.d()) / (f64::from(cfg.register_width()) * cfg.register_count() as f64))
        .sqrt()
}

/// First-order bias-correction constant `c` (eq. 2).
pub fn bias_correction_constant(t: u8, d: u8) -> f64 {
    let (b, a) = base_and_shift(t, d);
    let shift = a - 1.0;
    b.ln() * (1.0 + 2.0 * shift) * hurwitz_zeta(3.0, a) / hurwitz_zeta(2.0, a).powi(2)
}

pub(crate) fn ml_estimate(
    cfg: &ExaLogLogConfig,
    coeffs: &MlCoefficients,
    bias_correction: bool,
) -> Estimate {
    let name = if bias_correction {
        "exaloglog-ml-bias-corrected"
    } else {
        "exaloglog-ml"
    };
    let m = cfg.register_count() as f64;
    let mut est = Estimate {
        value: None,
        status: EstimateStatus::Ok,
        estimator: name,
        estimator_version: ML_ESTIMATOR_VERSION,
        uncertainty: None,
        iterations: None,
    };
    match solve_ml(m, coeffs) {
        Err(EstimateStatus::Empty) => {
            est.status = EstimateStatus::Empty;
            est.value = Some(0.0);
        }
        Err(status) => est.status = status,
        Ok((n, it, converged)) => {
            est.iterations = Some(it);
            if !converged {
                est.status = EstimateStatus::NotConverged;
                return est;
            }
            let n = if bias_correction {
                n / (1.0 + bias_correction_constant(cfg.t(), cfg.d()) / m)
            } else {
                n
            };
            est.value = Some(n);
            est.uncertainty = Some(relative_interval(
                n,
                theoretical_rse(cfg),
                0.95,
                "asymptotic-theoretical-rse",
            ));
        }
    }
    est
}
