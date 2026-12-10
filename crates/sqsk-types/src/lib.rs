//! Core types and capability-oriented traits shared by SQSK sketch engines.
//!
//! Algorithms implement only the capabilities that are mathematically valid
//! for them; there is no catch-all sketch interface.

#![forbid(unsafe_code)]

pub mod math;

use std::fmt;

/// Error raised by sketch operations.
#[derive(Debug, Clone, PartialEq)]
pub enum SketchError {
    /// Parameters are outside the supported range.
    InvalidParameter(String),
    /// Two sketches cannot be combined because their configurations differ.
    Incompatible(String),
    /// A serialized or restored state violates an invariant.
    InvalidState(String),
}

impl fmt::Display for SketchError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidParameter(m) => write!(f, "invalid parameter: {m}"),
            Self::Incompatible(m) => write!(f, "incompatible sketches: {m}"),
            Self::InvalidState(m) => write!(f, "invalid sketch state: {m}"),
        }
    }
}

impl std::error::Error for SketchError {}

/// Outcome of an estimation procedure. Statistics are only reported as
/// values when the procedure succeeded; otherwise the value is `None`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EstimateStatus {
    /// Exact value (no approximation involved).
    Exact,
    /// Estimator converged / was evaluated within its validity range.
    Ok,
    /// The sketch is empty; the estimate is exactly zero.
    Empty,
    /// All registers are saturated; the true value exceeds the measurable range.
    Saturated,
    /// A numerical solver did not converge.
    NotConverged,
    /// The estimate is below the detection limit of the sketch.
    BelowDetectionLimit,
    /// The sketch does not estimate this quantity (e.g. a frequency sketch
    /// asked for a distinct count); the value is `None`.
    NotApplicable,
}

/// Uncertainty of an estimate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Uncertainty {
    /// Standard error in the units of the estimate.
    pub standard_error: f64,
    /// Lower confidence bound.
    pub lower: f64,
    /// Upper confidence bound.
    pub upper: f64,
    /// Confidence level in (0, 1).
    pub level: f64,
    /// How the uncertainty was derived.
    pub method: &'static str,
}

/// A statistic with its estimator, status and uncertainty.
#[derive(Debug, Clone, PartialEq)]
pub struct Estimate {
    /// Point estimate; `None` when no valid estimate exists.
    pub value: Option<f64>,
    /// Status of the estimator.
    pub status: EstimateStatus,
    /// Estimator identifier, e.g. `exaloglog-ml`.
    pub estimator: &'static str,
    /// Estimator version (bumped whenever results may change).
    pub estimator_version: u32,
    /// Uncertainty, when it can be quantified.
    pub uncertainty: Option<Uncertainty>,
    /// Number of solver iterations, when applicable.
    pub iterations: Option<u32>,
}

impl Estimate {
    /// An exact value.
    pub fn exact(value: f64, estimator: &'static str) -> Self {
        Self {
            value: Some(value),
            status: EstimateStatus::Exact,
            estimator,
            estimator_version: 1,
            uncertainty: None,
            iterations: None,
        }
    }

    /// Whether a numeric value is available.
    pub fn is_valid(&self) -> bool {
        self.value.is_some()
    }
}

/// Symmetric normal-approximation interval for an estimate with a known
/// relative standard error, truncated at zero.
pub fn relative_interval(value: f64, rse: f64, level: f64, method: &'static str) -> Uncertainty {
    let z = math::normal_quantile(0.5 + level / 2.0);
    let se = value * rse;
    Uncertainty {
        standard_error: se,
        lower: (value - z * se).max(0.0),
        upper: value + z * se,
        level,
        method,
    }
}

/// Implemented by every sketch.
pub trait Sketch {
    /// Stable algorithm name used in the registry and wire format.
    fn algorithm(&self) -> &'static str;
}

/// Sketches that accept 64-bit element hashes.
pub trait InsertHash: Sketch {
    /// Insert one 64-bit hash.
    fn insert_hash(&mut self, hash: u64);
}

/// Sketches that estimate the number of distinct elements.
pub trait Cardinality: Sketch {
    /// Estimate the distinct count.
    fn estimate_cardinality(&self) -> Estimate;
}

/// Sketches with a lossless union (merge) operation.
pub trait Mergeable: Sketch {
    /// Merge `other` into `self`. Fails if the configurations are incompatible.
    fn merge(&mut self, other: &Self) -> Result<(), SketchError>;
}
