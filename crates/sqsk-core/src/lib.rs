//! SQSK: sketch biological datasets once, then compare and merge anywhere.
//!
//! [`SketchSet`] binds a semantic profile, an element hasher and a list of
//! sketches. It is built by streaming an input, persisted as an `.sqsk`
//! container, restored, merged and queried.

#![forbid(unsafe_code)]

pub mod payload;
pub mod sourmash;

use serde_json::{Value, json};
use sqsk_bottomk::BottomK;
use sqsk_countmin::CountMin;
use sqsk_exact::ExactSmallSet;
use sqsk_exaloglog::{ExaLogLog, ExaLogLogConfig};
use sqsk_format::canonical_json::{parse_u64, u64_value};
use sqsk_format::registry::{BLOCK_FLAG_REQUIRED, Codec, block_type};
use sqsk_format::{Block, Container, Limits};
use sqsk_fracminhash::FracMinHash;
use sqsk_hash::{ElementHasher, HashAlgorithm};
use sqsk_hllpp::HyperLogLogPlusPlus;
use sqsk_hyperloglog::HyperLogLog;
use sqsk_interval::IntervalUnion;
use sqsk_probminhash::ProbMinHash;
use sqsk_profile::{ExtractionStats, Profile, UPolicy};
use sqsk_setsketch::{Params as SetSketchParams, SetSketch, Variant as SetSketchVariant};
use sqsk_spacesaving::SpaceSaving;
use sqsk_theta::ThetaSketch;
use sqsk_types::{Cardinality, Estimate, Mergeable};
use sqsk_ultraloglog::UltraLogLog;
use std::collections::HashSet;
use std::fmt;

/// Version of this producer.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// Error type of the high-level API.
#[derive(Debug)]
pub enum Error {
    /// Invalid user configuration.
    Config(String),
    /// Input could not be read or parsed.
    Input(String),
    /// Container format error.
    Format(sqsk_format::FormatError),
    /// Sketch error.
    Sketch(sqsk_types::SketchError),
    /// Sketch sets cannot be combined.
    Incompatible(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Config(m) => write!(f, "configuration: {m}"),
            Self::Input(m) => write!(f, "input: {m}"),
            Self::Format(e) => write!(f, "{e}"),
            Self::Sketch(e) => write!(f, "{e}"),
            Self::Incompatible(m) => write!(f, "incompatible: {m}"),
        }
    }
}

impl std::error::Error for Error {}

impl From<sqsk_format::FormatError> for Error {
    fn from(e: sqsk_format::FormatError) -> Self {
        Self::Format(e)
    }
}

impl From<sqsk_types::SketchError> for Error {
    fn from(e: sqsk_types::SketchError) -> Self {
        Self::Sketch(e)
    }
}

/// One sketch of a set.
#[derive(Debug, Clone, PartialEq)]
pub enum AnySketch {
    /// ExaLogLog.
    ExaLogLog(ExaLogLog),
    /// HyperLogLog.
    HyperLogLog(HyperLogLog),
    /// UltraLogLog.
    UltraLogLog(UltraLogLog),
    /// FracMinHash (scaled MinHash).
    FracMinHash(FracMinHash),
    /// Theta sketch.
    Theta(ThetaSketch),
    /// HyperLogLog++.
    HyperLogLogPlusPlus(HyperLogLogPlusPlus),
    /// Bottom-k (fixed-size MinHash).
    BottomK(BottomK),
    /// SetSketch1 or SetSketch2.
    SetSketch(SetSketch),
    /// Count-Min frequency sketch.
    CountMin(CountMin),
    /// SpaceSaving heavy hitters.
    SpaceSaving(SpaceSaving),
    /// ProbMinHash (probability Jaccard of weighted sets).
    ProbMinHash(ProbMinHash),
    /// Exact small set.
    ExactSmallSet(ExactSmallSet),
    /// Exact union of the intervals (interval profile only): covered bases.
    IntervalUnion(IntervalUnion),
}

/// Requested sketch configuration.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SketchSpec {
    /// ExaLogLog with the given parameters.
    ExaLogLog(ExaLogLogConfig),
    /// HyperLogLog with precision `p`.
    HyperLogLog(u8),
    /// UltraLogLog with precision `p`.
    UltraLogLog(u8),
    /// Theta sketch with nominal size `2^lg_k`.
    Theta(u8),
    /// HyperLogLog++ with normal and sparse precision.
    HyperLogLogPlusPlus(u8, u8),
    /// SetSketch (variant 1 or 2) with `m` registers and the paper's
    /// recommended `b = 1.001`, `a = 20`, `q = 65534`.
    SetSketch {
        /// 1 or 2.
        variant: u8,
        /// Number of registers.
        m: u32,
    },
    /// Count-Min with `hashes` rows of `buckets` counters.
    CountMin {
        /// Number of rows.
        hashes: u8,
        /// Buckets per row.
        buckets: u32,
    },
    /// ProbMinHash with `m` components.
    ProbMinHash {
        /// Number of components.
        m: u32,
    },
    /// SpaceSaving keeping `capacity` counters.
    SpaceSaving {
        /// Number of counters.
        capacity: u32,
    },
    /// Bottom-k with size `k` and abundance tracking.
    BottomK {
        /// Number of hashes kept.
        k: u32,
        /// Track abundances.
        abundance: bool,
    },
    /// FracMinHash with scaled factor and abundance tracking.
    FracMinHash {
        /// Scaled factor.
        scaled: u64,
        /// Track abundances.
        abundance: bool,
    },
    /// Exact small set with capacity.
    ExactSmallSet(u32),
    /// Exact interval union (interval profile only).
    IntervalUnion,
}

impl SketchSpec {
    /// Parse `ell`, `ell:t,d,p`, `hll`, `hll:p`, `ull`, `ull:p`, `fmh[:scaled]`, `fmh-abund[:scaled]`, `theta[:lg_k]`, `hllpp[:p[,sp]]`, `bottomk[:k]`, `bottomk-abund[:k]`, `ss1[:m]`, `ss2[:m]`, `cms[:hashes,buckets]`, `spacesaving[:capacity]`, `pmh[:m]`, `exact`, `exact:capacity`, `interval-union`.
    pub fn parse(s: &str) -> Result<Self, Error> {
        let (name, args) = s.split_once(':').unwrap_or((s, ""));
        let nums = |n: usize| -> Result<Vec<u32>, Error> {
            if args.is_empty() {
                return Ok(vec![]);
            }
            let v: Result<Vec<u32>, _> = args.split(',').map(|x| x.trim().parse::<u32>()).collect();
            let v = v.map_err(|_| Error::Config(format!("invalid sketch arguments in {s:?}")))?;
            if v.len() != n {
                return Err(Error::Config(format!(
                    "{name} expects {n} comma-separated values in {s:?}"
                )));
            }
            Ok(v)
        };
        let small = |x: u32| {
            u8::try_from(x).map_err(|_| Error::Config(format!("value {x} too large in {s:?}")))
        };
        match name {
            "ell" | "exaloglog" => {
                let v = nums(3)?;
                let cfg = if v.is_empty() {
                    ExaLogLogConfig::default_dense()
                } else {
                    ExaLogLogConfig::new(small(v[0])?, small(v[1])?, small(v[2])?)?
                };
                Ok(Self::ExaLogLog(cfg))
            }
            "hll" | "hyperloglog" => {
                let v = nums(1)?;
                let p = if v.is_empty() { 12 } else { small(v[0])? };
                HyperLogLog::new(p)?;
                Ok(Self::HyperLogLog(p))
            }
            "ull" | "ultraloglog" => {
                let v = nums(1)?;
                let p = if v.is_empty() { 12 } else { small(v[0])? };
                UltraLogLog::new(p)?;
                Ok(Self::UltraLogLog(p))
            }
            "fmh" | "fracminhash" | "fmh-abund" => {
                let v = nums(1)?;
                let scaled = if v.is_empty() { 1000 } else { u64::from(v[0]) };
                FracMinHash::new(scaled, false)?;
                Ok(Self::FracMinHash {
                    scaled,
                    abundance: name == "fmh-abund",
                })
            }
            "hllpp" | "hyperloglogplusplus" => {
                let v: Vec<u8> = if args.is_empty() {
                    vec![]
                } else {
                    args.split(',')
                        .map(|x| x.trim().parse::<u8>())
                        .collect::<Result<_, _>>()
                        .map_err(|_| Error::Config(format!("invalid sketch arguments in {s:?}")))?
                };
                let (p, sp) = match v[..] {
                    [] => (15, 20),
                    [p] => (p, p.saturating_add(5).min(sqsk_hllpp::MAX_SP)),
                    [p, sp] => (p, sp),
                    _ => return Err(Error::Config(format!("hllpp expects p or p,sp in {s:?}"))),
                };
                HyperLogLogPlusPlus::new(p, sp)?;
                Ok(Self::HyperLogLogPlusPlus(p, sp))
            }
            "cms" => {
                let v = nums(2)?;
                // Defaults: 5 rows (bound holds with probability 0.993) and
                // 2719 buckets (relative error e / 2719 = 0.1 %).
                let (h, b) = if v.is_empty() {
                    (5, 2719)
                } else {
                    (v[0], v[1])
                };
                let h = u8::try_from(h)
                    .map_err(|_| Error::Config(format!("cms hashes = {h} above 127")))?;
                CountMin::new(h, b, COUNT_MIN_SEED)?;
                Ok(Self::CountMin {
                    hashes: h,
                    buckets: b,
                })
            }
            "pmh" | "probminhash" => {
                let v = nums(1)?;
                let m = v.first().copied().unwrap_or(1024);
                ProbMinHash::new(m)?;
                Ok(Self::ProbMinHash { m })
            }
            "spacesaving" => {
                let v = nums(1)?;
                let c = v.first().copied().unwrap_or(1024);
                SpaceSaving::new(c)?;
                Ok(Self::SpaceSaving { capacity: c })
            }
            "ss1" | "ss2" => {
                let v = nums(1)?;
                let m = if v.is_empty() { 4096 } else { v[0] };
                SetSketch::new(SetSketchVariant::One, SetSketchParams::recommended(m))?;
                Ok(Self::SetSketch {
                    variant: if name == "ss1" { 1 } else { 2 },
                    m,
                })
            }
            "bottomk" | "bottomk-abund" => {
                let v = nums(1)?;
                let k = if v.is_empty() { 1000 } else { v[0] };
                BottomK::new(k as usize, false)?;
                Ok(Self::BottomK {
                    k,
                    abundance: name == "bottomk-abund",
                })
            }
            "theta" => {
                let v = nums(1)?;
                let lg_k = if v.is_empty() { 12 } else { small(v[0])? };
                ThetaSketch::new(lg_k)?;
                Ok(Self::Theta(lg_k))
            }
            "interval-union" => {
                nums(0)?;
                Ok(Self::IntervalUnion)
            }
            "exact" => {
                let v = nums(1)?;
                Ok(Self::ExactSmallSet(if v.is_empty() {
                    10_000
                } else {
                    v[0]
                }))
            }
            _ => Err(Error::Config(format!(
                "unknown sketch {name:?} (available: ell, hll, hllpp, ull, fmh, fmh-abund, bottomk, bottomk-abund, ss1, ss2, cms, spacesaving, pmh, theta, exact)"
            ))),
        }
    }

    /// A new empty sketch for this specification.
    pub fn create(self) -> AnySketch {
        match self {
            Self::ExaLogLog(c) => AnySketch::ExaLogLog(ExaLogLog::new(c)),
            Self::HyperLogLog(p) => AnySketch::HyperLogLog(HyperLogLog::new(p).expect("validated")),
            Self::UltraLogLog(p) => AnySketch::UltraLogLog(UltraLogLog::new(p).expect("validated")),
            Self::Theta(lg_k) => AnySketch::Theta(ThetaSketch::new(lg_k).expect("validated")),
            Self::SetSketch { variant, m } => AnySketch::SetSketch(
                SetSketch::new(
                    if variant == 1 {
                        SetSketchVariant::One
                    } else {
                        SetSketchVariant::Two
                    },
                    SetSketchParams::recommended(m),
                )
                .expect("validated"),
            ),
            Self::CountMin { hashes, buckets } => AnySketch::CountMin(
                CountMin::new(hashes, buckets, COUNT_MIN_SEED).expect("validated"),
            ),
            Self::ProbMinHash { m } => {
                AnySketch::ProbMinHash(ProbMinHash::new(m).expect("validated"))
            }
            Self::SpaceSaving { capacity } => {
                AnySketch::SpaceSaving(SpaceSaving::new(capacity).expect("validated"))
            }
            Self::BottomK { k, abundance } => {
                AnySketch::BottomK(BottomK::new(k as usize, abundance).expect("validated"))
            }
            Self::HyperLogLogPlusPlus(p, sp) => {
                AnySketch::HyperLogLogPlusPlus(HyperLogLogPlusPlus::new(p, sp).expect("validated"))
            }
            Self::FracMinHash { scaled, abundance } => {
                AnySketch::FracMinHash(FracMinHash::new(scaled, abundance).expect("validated"))
            }
            Self::ExactSmallSet(c) => AnySketch::ExactSmallSet(ExactSmallSet::new(c)),
            Self::IntervalUnion => AnySketch::IntervalUnion(IntervalUnion::new()),
        }
    }
}

impl AnySketch {
    /// Whether the sketch holds additive observation counts (frequencies,
    /// abundances, weights) that a merge of overlapping sources would double.
    pub fn is_additive(&self) -> bool {
        match self {
            Self::CountMin(_) | Self::SpaceSaving(_) | Self::ProbMinHash(_) => true,
            Self::FracMinHash(m) => m.track_abundance(),
            Self::BottomK(b) => b.track_abundance(),
            _ => false,
        }
    }

    /// The sketch without its additive part: unchanged for set sketches,
    /// abundances stripped from FracMinHash and bottom-k, `None` for purely
    /// additive sketches.
    pub fn without_additive(&self) -> Option<Self> {
        match self {
            Self::CountMin(_) | Self::SpaceSaving(_) | Self::ProbMinHash(_) => None,
            Self::FracMinHash(m) if m.track_abundance() => {
                let h: Vec<u64> = m.hashes().collect();
                Some(Self::FracMinHash(
                    FracMinHash::from_parts(m.scaled(), &h, None).expect("valid sketch"),
                ))
            }
            Self::BottomK(b) if b.track_abundance() => {
                let h: Vec<u64> = b.hashes().collect();
                Some(Self::BottomK(
                    BottomK::from_parts(b.k(), &h, None).expect("valid sketch"),
                ))
            }
            other => Some(other.clone()),
        }
    }

    /// Algorithm name.
    pub fn algorithm(&self) -> &'static str {
        match self {
            Self::ExaLogLog(_) => "exaloglog",
            Self::HyperLogLog(_) => "hyperloglog",
            Self::UltraLogLog(_) => "ultraloglog",
            Self::FracMinHash(_) => "fracminhash",
            Self::Theta(_) => "theta",
            Self::HyperLogLogPlusPlus(_) => "hyperloglogplusplus",
            Self::BottomK(_) => "bottom-k",
            Self::SetSketch(s) => sqsk_types::Sketch::algorithm(s),
            Self::CountMin(_) => "count-min",
            Self::SpaceSaving(_) => "space-saving",
            Self::ProbMinHash(_) => "probminhash",
            Self::ExactSmallSet(_) => "exact-small-set",
            Self::IntervalUnion(_) => "interval-union",
        }
    }

    /// Insert a 64-bit element hash.
    pub fn add(&mut self, h: u64) {
        match self {
            Self::ExaLogLog(s) => s.add(h),
            Self::HyperLogLog(s) => s.add(h),
            Self::UltraLogLog(s) => s.add(h),
            Self::FracMinHash(s) => s.add(h),
            Self::Theta(s) => s.add(h),
            Self::HyperLogLogPlusPlus(s) => s.add(h),
            Self::BottomK(s) => s.add(h),
            Self::SetSketch(s) => s.add(h),
            Self::CountMin(s) => s.update(h, 1),
            Self::SpaceSaving(s) => s.update(h, 1),
            Self::ProbMinHash(s) => s.add(h),
            Self::ExactSmallSet(s) => s.add(h),
            // Fed intervals by `SketchSet::build`, not element hashes.
            Self::IntervalUnion(_) => {}
        }
    }

    /// Default cardinality estimate.
    pub fn estimate(&self) -> Estimate {
        match self {
            Self::ExaLogLog(s) => s.estimate_cardinality(),
            Self::HyperLogLog(s) => s.estimate_cardinality(),
            Self::UltraLogLog(s) => s.estimate_cardinality(),
            Self::FracMinHash(s) => s.estimate_cardinality(),
            Self::Theta(s) => s.estimate_cardinality(),
            Self::HyperLogLogPlusPlus(s) => s.estimate_cardinality(),
            Self::BottomK(s) => s.estimate_cardinality(),
            Self::SetSketch(s) => s.estimate_cardinality(),
            Self::ProbMinHash(s) => {
                Estimate::exact(s.signature().distinct as f64, "probminhash-exact-distinct")
            }
            Self::SpaceSaving(_) => Estimate {
                value: None,
                status: sqsk_types::EstimateStatus::NotApplicable,
                estimator: "space-saving-frequency-only",
                estimator_version: 1,
                uncertainty: None,
                iterations: None,
            },
            Self::CountMin(_) => Estimate {
                value: None,
                status: sqsk_types::EstimateStatus::NotApplicable,
                estimator: "count-min-frequency-only",
                estimator_version: 1,
                uncertainty: None,
                iterations: None,
            },
            Self::ExactSmallSet(s) => s.estimate_cardinality(),
            Self::IntervalUnion(s) => Estimate::exact(
                s.covered_bases() as f64,
                "interval-union-exact-covered-bases",
            ),
        }
    }

    fn parameters(&self) -> Value {
        match self {
            Self::ExaLogLog(s) => {
                let c = s.config();
                json!({"t": c.t(), "d": c.d(), "p": c.p(), "register_width": c.register_width(),
                       "register_count": c.register_count(), "hash_bits": 64,
                       "representation": if s.is_sparse() { "sparse-tokens" } else { "dense-packed" },
                       "theoretical_rse": sqsk_exaloglog::theoretical_rse(&c)})
            }
            Self::HyperLogLog(s) => {
                json!({"p": s.p(), "register_width": 6, "register_count": 1u64 << s.p(), "hash_bits": 64,
                       "theoretical_rse": s.theoretical_rse()})
            }
            Self::UltraLogLog(s) => {
                json!({"p": s.p(), "register_width": 8, "register_count": 1u64 << s.p(), "hash_bits": 64,
                       "theoretical_rse": 0.760_862_100_272_518_2 / ((1u64 << s.p()) as f64).sqrt()})
            }
            Self::FracMinHash(s) => {
                json!({"scaled": u64_value(s.scaled()), "max_hash": u64_value(s.max_hash()),
                                           "track_abundance": s.track_abundance(), "hash_bits": 64})
            }
            Self::Theta(s) => json!({"lg_k": s.lg_k(), "nominal_entries": s.k(), "hash_bits": 63,
                                     "rebuild": "quickselect at 15/16 of 2k (Apache DataSketches)"}),
            Self::HyperLogLogPlusPlus(s) => json!({"p": s.p(), "sp": s.sp(), "register_width": 8,
                "register_count": 1u64 << s.p(), "hash_bits": 64,
                "theoretical_rse": 1.04 / ((1u64 << s.p()) as f64).sqrt(),
                "reference": "zetasketch 0.1.0 semantics"}),
            Self::BottomK(s) => {
                json!({"k": s.k(), "track_abundance": s.track_abundance(), "hash_bits": 64})
            }
            Self::SetSketch(s) => {
                let p = s.params();
                json!({"register_count": p.m, "base": p.b, "rate": p.a, "q": p.q, "hash_bits": 64,
                       "theoretical_rse": s.relative_standard_error(),
                       "reference": "Ertl 2021 (PVLDB 14(11)); implemented from the paper, no reference implementation"})
            }
            Self::CountMin(s) => {
                json!({"hashes": s.hashes(), "buckets": s.buckets(), "seed": u64_value(s.seed()),
                                        "reference": "Apache DataSketches Java 9.1.0 semantics"})
            }
            Self::ProbMinHash(s) => {
                json!({"m": s.m(), "similarity": "probability Jaccard J_P (scale-invariant)",
                                           "weights": "exact element multiplicities", "merge": "unsupported"})
            }
            Self::SpaceSaving(s) => {
                json!({"capacity": s.capacity(), "reference": "stream-lib 2.9.8 StreamSummary semantics"})
            }
            Self::ExactSmallSet(s) => json!({"capacity": s.capacity()}),
            Self::IntervalUnion(s) => json!({
                "quantity": "covered bases: distinct genomic positions in the union of the intervals (not distinct records)",
                "coordinates": "0-based half-open; adjacent intervals joined (bedtools merge)",
                "merged_intervals": u64_value(s.interval_count()),
                "contigs": u64_value(s.contig_count()),
                "covered_bases": u64_value(s.covered_bases())}),
        }
    }

    /// Registry block type of this sketch.
    pub fn block_type(&self) -> u16 {
        match self {
            Self::ExaLogLog(_) => block_type::EXALOGLOG_PACKED,
            Self::HyperLogLog(_) => block_type::HYPERLOGLOG,
            Self::UltraLogLog(_) => block_type::ULTRALOGLOG,
            Self::FracMinHash(_) => block_type::FRACMINHASH,
            Self::Theta(_) => block_type::THETA,
            Self::HyperLogLogPlusPlus(_) => block_type::HYPERLOGLOG_PLUS_PLUS,
            Self::BottomK(_) => block_type::BOTTOM_K,
            Self::CountMin(_) => block_type::COUNT_MIN,
            Self::SpaceSaving(_) => block_type::SPACE_SAVING,
            Self::ProbMinHash(_) => block_type::PROBMINHASH,
            Self::SetSketch(s) => match s.variant() {
                SetSketchVariant::One => block_type::SETSKETCH1,
                SetSketchVariant::Two => block_type::SETSKETCH2,
            },
            Self::ExactSmallSet(_) => block_type::EXACT_SMALL_SET,
            Self::IntervalUnion(_) => block_type::INTERVAL_UNION,
        }
    }

    /// Wire payload of this sketch (decoded by [`AnySketch::decode`]).
    pub fn encode(&self) -> Vec<u8> {
        match self {
            Self::ExaLogLog(s) => payload::encode_exaloglog(s),
            Self::HyperLogLog(s) => payload::encode_hyperloglog(s),
            Self::UltraLogLog(s) => payload::encode_ultraloglog(s),
            Self::FracMinHash(s) => payload::encode_fracminhash(s),
            Self::Theta(s) => payload::encode_theta(s),
            Self::HyperLogLogPlusPlus(s) => payload::encode_hllpp(s),
            Self::BottomK(s) => payload::encode_bottomk(s),
            Self::SetSketch(s) => payload::encode_setsketch(s),
            Self::CountMin(s) => payload::encode_countmin(s),
            Self::SpaceSaving(s) => payload::encode_spacesaving(s),
            Self::ProbMinHash(s) => payload::encode_probminhash(s),
            Self::ExactSmallSet(s) => payload::encode_exact_set(s),
            Self::IntervalUnion(s) => payload::encode_interval_union(s),
        }
    }

    /// Decode a payload of a known block type; `None` for other types.
    pub fn decode(block_type: u16, b: &[u8]) -> Result<Option<Self>, Error> {
        Ok(Some(match block_type {
            block_type::EXALOGLOG_PACKED => Self::ExaLogLog(payload::decode_exaloglog(b)?),
            block_type::HYPERLOGLOG => Self::HyperLogLog(payload::decode_hyperloglog(b)?),
            block_type::ULTRALOGLOG => Self::UltraLogLog(payload::decode_ultraloglog(b)?),
            block_type::FRACMINHASH => Self::FracMinHash(payload::decode_fracminhash(b)?),
            block_type::THETA => Self::Theta(payload::decode_theta(b)?),
            block_type::HYPERLOGLOG_PLUS_PLUS => {
                Self::HyperLogLogPlusPlus(payload::decode_hllpp(b)?)
            }
            block_type::BOTTOM_K => Self::BottomK(payload::decode_bottomk(b)?),
            block_type::COUNT_MIN => Self::CountMin(payload::decode_countmin(b)?),
            block_type::SPACE_SAVING => Self::SpaceSaving(payload::decode_spacesaving(b)?),
            block_type::PROBMINHASH => Self::ProbMinHash(payload::decode_probminhash(b)?),
            block_type::SETSKETCH1 => {
                Self::SetSketch(payload::decode_setsketch(b, SetSketchVariant::One)?)
            }
            block_type::SETSKETCH2 => {
                Self::SetSketch(payload::decode_setsketch(b, SetSketchVariant::Two)?)
            }
            block_type::EXACT_SMALL_SET => Self::ExactSmallSet(payload::decode_exact_set(b)?),
            block_type::INTERVAL_UNION => Self::IntervalUnion(payload::decode_interval_union(b)?),
            _ => return Ok(None),
        }))
    }

    fn merge(&mut self, other: &Self) -> Result<(), Error> {
        match (self, other) {
            (Self::ExaLogLog(a), Self::ExaLogLog(b)) => a.merge(b)?,
            (Self::HyperLogLog(a), Self::HyperLogLog(b)) => a.merge(b)?,
            (Self::UltraLogLog(a), Self::UltraLogLog(b)) => a.merge(b)?,
            (Self::FracMinHash(a), Self::FracMinHash(b)) => a.merge(b)?,
            (Self::Theta(a), Self::Theta(b)) => a.merge(b)?,
            (Self::HyperLogLogPlusPlus(a), Self::HyperLogLogPlusPlus(b)) => a.merge(b)?,
            (Self::BottomK(a), Self::BottomK(b)) => a.merge(b)?,
            (Self::SetSketch(a), Self::SetSketch(b)) => a.merge(b)?,
            (Self::CountMin(a), Self::CountMin(b)) => a.merge(b)?,
            (Self::SpaceSaving(a), Self::SpaceSaving(b)) => a.merge(b)?,
            (Self::ProbMinHash(a), Self::ProbMinHash(b)) => a.merge(b)?,
            (Self::ExactSmallSet(a), Self::ExactSmallSet(b)) => a.merge(b)?,
            (Self::IntervalUnion(a), Self::IntervalUnion(b)) => a.merge(b),
            (a, b) => {
                return Err(Error::Incompatible(format!(
                    "cannot merge {} with {}",
                    a.algorithm(),
                    b.algorithm()
                )));
            }
        }
        Ok(())
    }
}

/// Seed of Count-Min sketches built by SQSK (DataSketches' default update
/// seed). Bucket hashing only; element hashes carry the set's own seed.
pub const COUNT_MIN_SEED: u64 = 9001;

/// Relation between the source observations of two sets.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Overlap {
    /// The same sources.
    Identical,
    /// No source in common.
    Disjoint,
    /// Some sources in common.
    Partial,
    /// At least one side has no recorded sources.
    Unknown,
}

impl Overlap {
    /// Short name.
    pub fn name(self) -> &'static str {
        match self {
            Self::Identical => "identical",
            Self::Disjoint => "disjoint",
            Self::Partial => "partial",
            Self::Unknown => "unknown",
        }
    }
}

/// Set operation for [`SketchSet::set_operation`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SetOp {
    /// `A ∩ B`.
    Intersection,
    /// `A \ B`.
    Difference,
}

/// Description of the source dataset.
#[derive(Debug, Clone, PartialEq)]
pub struct SourceInfo {
    /// Media type.
    pub media_type: String,
    /// Compression name.
    pub compression: String,
    /// Raw byte length.
    pub byte_length: u64,
    /// SHA-256 of the raw bytes (hex).
    pub sha256: String,
    /// File name without directories, if known and requested.
    pub name: Option<String>,
    /// SAM/BAM record filter applied to this source (canonical text, e.g.
    /// `exclude-duplicates,min-mapq=20`); `None` when every record was kept.
    pub record_filter: Option<String>,
}

/// A profile, hasher and sketches over one dataset (or a merge of several).
#[derive(Debug, Clone)]
pub struct SketchSet {
    profile: Profile,
    hasher: ElementHasher,
    sketches: Vec<AnySketch>,
    stats: ExtractionStats,
    /// False for imported or derived sets whose exact statistics are unknown.
    stats_known: bool,
    sources: Vec<SourceInfo>,
    parents: Vec<String>,
    /// Additive sketches removed by a merge of overlapping observations.
    dropped_additive: Vec<String>,
    /// Optional blocks this version does not understand, preserved on copy.
    opaque_blocks: Vec<Block>,
    /// Metadata `extensions`, preserved on copy.
    extensions: Value,
    /// Metadata `reference_identifiers`, preserved on copy.
    reference_identifiers: Value,
}

/// Build configuration.
#[derive(Debug, Clone)]
pub struct BuildConfig {
    /// Semantic profile.
    pub profile: Profile,
    /// Sketches to build.
    pub sketches: Vec<SketchSpec>,
    /// Hash algorithm (native XXH3-64 by default).
    pub hash: HashAlgorithm,
    /// Hash seed.
    pub seed: u64,
    /// Record the input file name (no directories) in metadata.
    pub record_file_name: bool,
    /// SAM/BAM record filter (default keeps every primary record).
    pub alignment_filter: sqsk_alignment::Filter,
    /// Reference FASTA: CRAM decoding, or variant left alignment (trim-only
    /// when absent).
    pub reference: Option<String>,
}

impl BuildConfig {
    /// Default: canonical DNA 31-mers, ExaLogLog default + exact small set.
    pub fn default_kmers() -> Self {
        Self {
            profile: Profile::DnaKmer {
                k: 31,
                canonical: true,
                u_policy: UPolicy::ToT,
            },
            sketches: vec![
                SketchSpec::ExaLogLog(ExaLogLogConfig::default_dense()),
                SketchSpec::ExactSmallSet(10_000),
            ],
            hash: HashAlgorithm::Xxh3_64,
            seed: 0,
            record_file_name: false,
            alignment_filter: sqsk_alignment::Filter::default(),
            reference: None,
        }
    }
}

impl SketchSet {
    /// Empty set.
    pub fn new(cfg: &BuildConfig) -> Result<Self, Error> {
        if cfg.sketches.is_empty() {
            return Err(Error::Config("at least one sketch is required".into()));
        }
        if cfg.sketches.contains(&SketchSpec::IntervalUnion) && cfg.profile != Profile::Interval {
            return Err(Error::Config(
                "the interval-union sketch needs the interval profile".into(),
            ));
        }
        Self::new_empty(cfg)
    }

    /// A set with the configured profile and hash; sketches are created from
    /// `cfg.sketches` (which may be empty for imported or derived sets).
    pub(crate) fn new_empty(cfg: &BuildConfig) -> Result<Self, Error> {
        cfg.profile.validate().map_err(|e| Error::Config(e.0))?;
        let hasher = ElementHasher::new(cfg.hash, cfg.seed, &cfg.profile.hash_domain())
            .map_err(|e| Error::Config(e.to_string()))?;
        if matches!(cfg.profile, Profile::SourmashDna { .. })
            && cfg.hash != HashAlgorithm::SourmashMurmur64
        {
            return Err(Error::Config(
                "the sourmash-dna profile requires the sourmash_compatible hash".into(),
            ));
        }
        Ok(Self {
            profile: cfg.profile.clone(),
            hasher,
            sketches: cfg.sketches.iter().map(|s| s.create()).collect(),
            stats: ExtractionStats::default(),
            stats_known: true,
            sources: vec![],
            parents: vec![],
            dropped_additive: vec![],
            opaque_blocks: vec![],
            extensions: json!({}),
            reference_identifiers: json!([]),
        })
    }

    /// Stream a FASTA/FASTQ input (path or `-`) into the sketches.
    pub fn build(cfg: &BuildConfig, path: &str) -> Result<Self, Error> {
        // variant-allele: the reference (if any) fixes the profile.
        let mut resolved = cfg.clone();
        let reference = match (cfg.profile.variant_reference(), &cfg.reference) {
            (Some(want), Some(rp)) => {
                let ri = sqsk_io::open(rp).map_err(|e| Error::Input(format!("{rp}: {e}")))?;
                let r = sqsk_variant::Reference::from_fasta(ri.reader)
                    .map_err(|e| Error::Input(format!("{rp}: {e}")))?;
                if want.as_ref().is_some_and(|w| w != r.digest()) {
                    return Err(Error::Config(format!(
                        "{rp}: reference content differs from the profile's reference"
                    )));
                }
                resolved.profile = cfg.profile.with_variant_reference(Some(r.digest().into()));
                Some(r)
            }
            (Some(Some(_)), None) => {
                return Err(Error::Config(format!(
                    "this {} profile needs its reference FASTA",
                    cfg.profile.id()
                )));
            }
            _ => None,
        };
        let cfg = &resolved;
        // A reference outside the variant profiles is for CRAM decoding.
        let cram_reference = cfg
            .reference
            .as_ref()
            .filter(|_| cfg.profile.variant_reference().is_none());
        let mut input = sqsk_io::open(path).map_err(|e| Error::Input(format!("{path}: {e}")))?;
        let mut set = Self::new(cfg)?;
        let compression = input.compression;
        let digest = input.digest.clone();
        let mut rec = sqsk_fastx::Record::default();
        let mut buf = Vec::new();
        let in_err = |e: &dyn std::fmt::Display| Error::Input(format!("{path}: {e}"));
        let head = input.reader.fill_buf().map_err(|e| in_err(&e))?;
        let alignment_kind = sqsk_alignment::sniff(head);
        if cram_reference.is_some() && alignment_kind != Some(sqsk_alignment::Kind::Cram) {
            return Err(in_err(
                &"--reference applies only to CRAM input and the variant profiles",
            ));
        }
        let media_type = if set.profile.needs_intervals() {
            if !cfg.alignment_filter.is_default() {
                return Err(in_err(&"record filters apply only to SAM or BAM input"));
            }
            let mut reader = sqsk_interval::IntervalReader::new(input.reader);
            let mut iv = sqsk_interval::Interval::default();
            let feature = match &set.profile {
                Profile::AnnotationFeature { feature_type } => Some(feature_type.clone()),
                _ => None,
            };
            while reader.next_interval(&mut iv).map_err(|e| in_err(&e))? {
                if let Some(t) = &feature {
                    let format = reader.format().expect("known after a row");
                    if format == sqsk_interval::Format::Bed {
                        return Err(in_err(
                            &"the annotation-feature profile needs GFF3 or GTF input",
                        ));
                    }
                    if iv.feature_type != t.as_bytes() {
                        continue;
                    }
                    match sqsk_interval::feature_id(format, &iv.feature_type, &iv.attributes) {
                        Some(id) => {
                            buf.clear();
                            buf.extend_from_slice(t.as_bytes());
                            buf.push(0);
                            buf.extend_from_slice(&id);
                            set.add_element(&buf);
                        }
                        None => set.stats.filtered += 1,
                    }
                    continue;
                }
                iv.encode(&mut buf);
                set.add_element(&buf);
                for s in set.sketches.iter_mut() {
                    if let AnySketch::IntervalUnion(u) = s {
                        u.add(&iv.contig, iv.start, iv.end);
                    }
                }
            }
            for s in set.sketches.iter_mut() {
                if let AnySketch::IntervalUnion(u) = s {
                    u.normalize();
                }
            }
            set.stats.records += reader.stats().records;
            reader
                .format()
                .map_or("text/x-bed", sqsk_interval::Format::media_type)
        } else if let Some(kind) = sqsk_variant::sniff(head) {
            if !set.profile.needs_variants() {
                return Err(in_err(&format!(
                    "VCF/BCF input needs a variant profile (not {})",
                    set.profile.id()
                )));
            }
            if !cfg.alignment_filter.is_default() {
                return Err(in_err(&"record filters apply only to SAM or BAM input"));
            }
            let mut reader =
                sqsk_variant::VariantReader::new(kind, input.reader).map_err(|e| in_err(&e))?;
            if let Profile::VariantVrs { .. } = set.profile {
                let r = reference.as_ref().ok_or_else(|| {
                    Error::Config("the variant-vrs profile needs --reference".into())
                })?;
                while let Some(ids) = reader.next_vrs_record(r).map_err(|e| in_err(&e))? {
                    for id in ids {
                        set.add_element(id.as_bytes());
                    }
                }
            }
            while matches!(set.profile, Profile::VariantSv) {
                let Some(elements) = reader.next_sv_record().map_err(|e| in_err(&e))? else {
                    break;
                };
                for e in elements {
                    set.add_element(&e);
                }
            }
            while !matches!(set.profile, Profile::VariantSv | Profile::VariantVrs { .. })
                && let Some(a) = reader
                    .next_allele(reference.as_ref())
                    .map_err(|e| in_err(&e))?
            {
                a.encode(&mut buf);
                if let Profile::VariantGenotype { .. } = set.profile {
                    let n = buf.len();
                    for (sample, gt) in reader.genotypes(&a).map_err(|e| in_err(&e))? {
                        buf.truncate(n);
                        buf.push(0);
                        buf.extend_from_slice(sample.as_bytes());
                        buf.push(0);
                        buf.extend_from_slice(gt.as_bytes());
                        set.add_element(&buf);
                    }
                } else {
                    set.add_element(&buf);
                }
            }
            let st = reader.stats();
            set.stats.records += st.records;
            set.stats.filtered += st.skipped;
            kind.media_type()
        } else if set.profile.needs_variants() {
            return Err(in_err(&format!(
                "the {} profile needs VCF or BCF input",
                set.profile.id()
            )));
        } else if let Some(kind) = sqsk_alignment::sniff(head) {
            // SAM/BAM: reads in their original orientation (sqsk-alignment).
            let repo = match (kind, cram_reference) {
                (sqsk_alignment::Kind::Cram, Some(rp)) => {
                    let ri = sqsk_io::open(rp).map_err(|e| Error::Input(format!("{rp}: {e}")))?;
                    Some(
                        sqsk_alignment::load_reference(ri.reader)
                            .map_err(|e| Error::Input(format!("{rp}: {e}")))?,
                    )
                }
                (sqsk_alignment::Kind::Cram, None) => None,
                _ => None,
            };
            let mut reader =
                sqsk_alignment::AlignmentReader::with_reference(kind, input.reader, repo)
                    .map_err(|e| in_err(&e))?
                    .with_filter(cfg.alignment_filter.clone());
            if let Profile::AlignmentPosition { anchor } = set.profile {
                while let Some(kept) = reader
                    .next_position(anchor, &mut buf)
                    .map_err(|e| in_err(&e))?
                {
                    set.stats.records += 1;
                    if kept {
                        set.add_element(&buf);
                    } else {
                        set.stats.filtered += 1;
                    }
                }
            } else if let Profile::AlignmentRecord = set.profile {
                while let Some(kept) = reader.next_alignment(&mut buf).map_err(|e| in_err(&e))? {
                    set.stats.records += 1;
                    if kept {
                        set.add_element(&buf);
                    } else {
                        set.stats.filtered += 1;
                    }
                }
            } else if let Profile::Fragment = set.profile {
                while let Some(kept) = reader.next_fragment(&mut buf).map_err(|e| in_err(&e))? {
                    set.stats.records += 1;
                    if kept {
                        set.add_element(&buf);
                    } else {
                        set.stats.filtered += 1;
                    }
                }
            } else {
                while reader.next_record(&mut rec).map_err(|e| in_err(&e))? {
                    set.add_record(&rec, &mut buf)?;
                }
                set.stats.filtered += reader.stats().excluded;
            }
            kind.media_type()
        } else {
            if set.profile.needs_alignments() {
                return Err(Error::Input(format!(
                    "{path}: the {} profile needs SAM or BAM input",
                    set.profile.id()
                )));
            }
            if !cfg.alignment_filter.is_default() {
                return Err(Error::Input(format!(
                    "{path}: record filters apply only to SAM or BAM input"
                )));
            }
            let mut reader = sqsk_fastx::Reader::new(input.reader);
            while reader.next_record(&mut rec).map_err(|e| in_err(&e))? {
                set.add_record(&rec, &mut buf)?;
            }
            reader
                .format()
                .map_or("application/octet-stream", |f| f.media_type())
        };
        let record_filter = filter_text(&cfg.alignment_filter);
        let name = (cfg.record_file_name && path != "-")
            .then(|| {
                std::path::Path::new(path)
                    .file_name()
                    .map(|n| n.to_string_lossy().into_owned())
            })
            .flatten();
        set.sources.push(SourceInfo {
            media_type: media_type.into(),
            compression: compression.name().into(),
            byte_length: digest.byte_length(),
            sha256: digest.sha256_hex(),
            name,
            record_filter,
        });
        Ok(set)
    }

    /// Add one encoded element (counted in the statistics).
    pub fn add_element(&mut self, e: &[u8]) {
        self.stats.elements += 1;
        let h = self.hasher.hash(e);
        for s in self.sketches.iter_mut() {
            s.add(h);
        }
    }

    /// Add one parsed record.
    pub fn add_record(&mut self, rec: &sqsk_fastx::Record, buf: &mut Vec<u8>) -> Result<(), Error> {
        let hasher = &self.hasher;
        let sketches = &mut self.sketches;
        self.profile
            .extract(rec, &mut self.stats, buf, &mut |e| {
                let h = hasher.hash(e);
                for s in sketches.iter_mut() {
                    s.add(h);
                }
            })
            .map_err(|e| Error::Input(e.0))
    }

    /// Sampled frequency spectrum of the first FracMinHash with abundances,
    /// as JSON (`None` without one).
    pub fn spectrum(&self) -> Option<Value> {
        let mh = self.sketches.iter().find_map(|s| match s {
            AnySketch::FracMinHash(m) if m.track_abundance() => Some(m),
            _ => None,
        })?;
        let sp = sqsk_spectrum::Spectrum::from_fracminhash(mh).expect("abundances tracked");
        let est =
            |e: sqsk_spectrum::Est| json!({"value": e.value, "standard_error": e.standard_error});
        let sample: std::collections::BTreeMap<u64, u64> = sp.sample_histogram().collect();
        let dist = sp.abundance_distribution();
        Some(json!({
            "sampling": {"scaled": mh.scaled(), "max_hash": u64_value(mh.max_hash()), "tau": sp.tau(), "threshold": "fixed"},
            "sample_distinct": mh.len(),
            "estimator": "horvitz-thompson (f_r / tau, binomial standard error)",
            "singletons": est(sp.frequency(1)),
            "doubletons": est(sp.frequency(2)),
            "richness": est(sp.richness()),
            "moments": (0..=2).map(|p| est(sp.moment(p))).collect::<Vec<_>>(),
            "saturation": sp.saturation(),
            "good_turing_coverage": sp.coverage(),
            "histogram": sp.histogram().into_iter().zip(dist).map(|((r, e), (_, fd, fm))| json!({
                "multiplicity": r, "sample_count": sample[&r],
                "estimate": e.value, "standard_error": e.standard_error,
                "fraction_of_distinct": fd, "fraction_of_total": fm})).collect::<Vec<_>>(),
        }))
    }

    /// Heavy hitters of the SpaceSaving sketch: at most `n` counters from the
    /// largest count down, as JSON (`None` without a SpaceSaving sketch).
    pub fn top(&self, n: usize) -> Option<Value> {
        self.sketches.iter().find_map(|s| match s {
            AnySketch::SpaceSaving(x) => Some(json!({
                "capacity": x.capacity(),
                "total_weight": x.total_weight(),
                "absent_upper_bound": x.absent_upper_bound(),
                "counters": x.top().iter().take(n).map(|c| json!({
                    "hash": u64_value(c.item), "count": c.count, "lower_bound": c.count - c.error})).collect::<Vec<_>>(),
            })),
            _ => None,
        })
    }

    /// Frequencies of the elements of `seq` (e.g. one k-mer) in this set:
    /// for each element in order, Count-Min estimates and upper bounds and,
    /// when an exact set is present, its membership.
    pub fn frequency(&self, seq: &[u8]) -> Result<Vec<Value>, Error> {
        let rec = sqsk_fastx::Record {
            header: b"query".to_vec(),
            seq: seq.to_vec(),
            qual: None,
        };
        let mut hashes = Vec::new();
        let mut stats = ExtractionStats::default();
        self.profile
            .extract(&rec, &mut stats, &mut Vec::new(), &mut |e| {
                hashes.push(self.hasher.hash(e))
            })
            .map_err(|e| Error::Input(e.0))?;
        Ok(hashes
            .iter()
            .map(|&h| {
                let mut v = json!({"hash": u64_value(h)});
                for s in &self.sketches {
                    match s {
                        AnySketch::CountMin(c) => {
                            v["count_min"] = json!({"estimate": c.estimate(h), "upper_bound": c.upper_bound(h),
                                                    "confidence": c.confidence()});
                        }
                        AnySketch::SpaceSaving(x) => {
                            let (lower, upper) = x.bounds(h);
                            v["space_saving"] = json!({"lower_bound": lower, "upper_bound": upper});
                        }
                        AnySketch::ExactSmallSet(x) if !x.overflowed() => {
                            v["present_exact"] = json!(x.hashes().any(|y| y == h));
                        }
                        _ => {}
                    }
                }
                v
            })
            .collect())
    }

    /// Profile.
    pub fn profile(&self) -> &Profile {
        &self.profile
    }

    /// Element hasher.
    pub fn hasher(&self) -> &ElementHasher {
        &self.hasher
    }

    /// Sketches.
    pub fn sketches(&self) -> &[AnySketch] {
        &self.sketches
    }

    /// Exact extraction statistics.
    pub fn stats(&self) -> &ExtractionStats {
        &self.stats
    }

    /// Whether the exact statistics are known (false for imported or derived sets).
    pub fn stats_known(&self) -> bool {
        self.stats_known
    }

    /// Mark the exact statistics as unknown (imported or derived sets).
    pub fn forget_stats(&mut self) {
        self.stats = ExtractionStats::default();
        self.stats_known = false
    }

    /// Sources.
    pub fn sources(&self) -> &[SourceInfo] {
        &self.sources
    }

    /// Merge another set built with the same profile, hash and sketch list.
    /// Exact statistics are summed (they count records/elements with
    /// multiplicity across inputs); distinct counts come from the sketches.
    pub fn merge(&mut self, other: &Self) -> Result<(), Error> {
        self.merge_with(other, false).map(|_| ())
    }

    /// Observed sources: the SHA-256 digests of their bytes, sorted; `None`
    /// when unknown (no recorded source, e.g. imported or derived sets).
    pub fn observation_scope(&self) -> Option<Vec<String>> {
        if self.sources.is_empty() {
            return None;
        }
        let mut v: Vec<String> = self.sources.iter().map(|s| s.sha256.clone()).collect();
        v.sort();
        v.dedup();
        Some(v)
    }

    /// How the observations of two sets relate.
    pub fn observation_overlap(&self, other: &Self) -> Overlap {
        match (self.observation_scope(), other.observation_scope()) {
            (Some(a), Some(b)) if a == b => Overlap::Identical,
            (Some(a), Some(b)) if a.iter().all(|x| b.binary_search(x).is_err()) => {
                Overlap::Disjoint
            }
            (Some(_), Some(_)) => Overlap::Partial,
            _ => Overlap::Unknown,
        }
    }

    /// Provenance-aware merge (MEMO section 20):
    /// - identical observations: the result equals `self` (set sketches are
    ///   idempotent and additive values must not double count);
    /// - disjoint observations: set sketches are united and additive values
    ///   (statistics, Count-Min, SpaceSaving, abundances) summed;
    /// - partial or unknown overlap: set sketches are united and statistics
    ///   become unknown; additive sketches are an error unless
    ///   `drop_additive`, which removes Count-Min and SpaceSaving and strips
    ///   abundances, recording what was dropped.
    pub fn merge_with(&mut self, other: &Self, drop_additive: bool) -> Result<Overlap, Error> {
        self.check_comparable(other)?;
        if self.sketches.len() != other.sketches.len() {
            return Err(Error::Incompatible("different numbers of sketches".into()));
        }
        let overlap = self.observation_overlap(other);
        match overlap {
            Overlap::Identical => {
                // Same parameters are still required (a trial merge checks
                // them; ProbMinHash, never mergeable, only needs equal size).
                for (a, b) in self.sketches.iter().zip(&other.sketches) {
                    match (a, b) {
                        (AnySketch::ProbMinHash(x), AnySketch::ProbMinHash(y)) => {
                            x.jaccard(y)?;
                        }
                        _ => a.clone().merge(b)?,
                    }
                }
                self.merge_rest_metadata();
            }
            Overlap::Disjoint => {
                // ProbMinHash never merges (weights must be aggregated
                // first); with drop_additive it is dropped like elsewhere.
                let mut merged = Vec::new();
                let mut dropped = Vec::new();
                for (a, b) in self.sketches.iter().zip(&other.sketches) {
                    if drop_additive && matches!(a, AnySketch::ProbMinHash(_)) {
                        dropped.push(a.algorithm().to_string());
                        continue;
                    }
                    let mut x = a.clone();
                    x.merge(b)?;
                    merged.push(x);
                }
                if merged.is_empty() {
                    return Err(Error::Incompatible(
                        "no sketch remains after dropping ProbMinHash".into(),
                    ));
                }
                self.merge_rest(other, merged);
                for d in dropped {
                    if !self.dropped_additive.contains(&d) {
                        self.dropped_additive.push(d);
                    }
                }
            }
            Overlap::Partial | Overlap::Unknown => {
                let additive: Vec<&'static str> = self
                    .sketches
                    .iter()
                    .chain(&other.sketches)
                    .filter(|s| s.is_additive())
                    .map(|s| s.algorithm())
                    .collect();
                if !additive.is_empty() && !drop_additive {
                    return Err(Error::Incompatible(format!(
                        "the inputs share or may share source observations ({}); additive sketches ({}) would double count. \
                         Merge with --drop-additive to keep only the set sketches",
                        overlap.name(),
                        additive.join(", ")
                    )));
                }
                let mut merged = Vec::new();
                let mut dropped = Vec::new();
                for (a, b) in self.sketches.iter().zip(&other.sketches) {
                    match (a.without_additive(), b.without_additive()) {
                        (Some(mut x), Some(y)) => {
                            if a.is_additive() {
                                dropped.push(format!("{} abundances", a.algorithm()));
                            }
                            x.merge(&y)?;
                            merged.push(x);
                        }
                        _ => dropped.push(a.algorithm().to_string()),
                    }
                }
                if merged.is_empty() {
                    return Err(Error::Incompatible(
                        "no set sketch remains after dropping additive sketches".into(),
                    ));
                }
                self.merge_rest(other, merged);
                self.forget_stats();
                for d in dropped {
                    if !self.dropped_additive.contains(&d) {
                        self.dropped_additive.push(d);
                    }
                }
            }
        }
        Ok(overlap)
    }

    /// Metadata reset shared by every merge outcome.
    fn merge_rest_metadata(&mut self) {
        self.opaque_blocks.clear();
        self.extensions = json!({});
        self.reference_identifiers = json!([]);
        self.parents.clear();
    }

    fn check_comparable(&self, other: &Self) -> Result<(), Error> {
        if self.profile != other.profile {
            return Err(Error::Incompatible(format!(
                "profiles differ: {} vs {}",
                self.profile.hash_domain(),
                other.profile.hash_domain()
            )));
        }
        if self.hasher.algorithm() != other.hasher.algorithm()
            || self.hasher.seed() != other.hasher.seed()
        {
            return Err(Error::Incompatible("hash algorithm or seed differs".into()));
        }
        let filters = |s: &Self| -> std::collections::BTreeSet<Option<String>> {
            s.sources.iter().map(|x| x.record_filter.clone()).collect()
        };
        let (a, b) = (filters(self), filters(other));
        if !a.is_empty() && !b.is_empty() && a != b {
            return Err(Error::Incompatible(format!(
                "SAM/BAM record filters differ: {a:?} vs {b:?}"
            )));
        }
        Ok(())
    }

    /// Pairwise similarity of two sets with the same profile and hash. Each
    /// sketch of `self` is compared with the first sketch of the same
    /// algorithm in `other`:
    /// - exact small sets: exact intersection, Jaccard and containments;
    /// - FracMinHash: values on the hash samples (downsampled to the larger
    ///   scaled), which estimate the dataset values;
    /// - ExaLogLog, HyperLogLog, UltraLogLog: inclusion-exclusion from
    ///   cardinality estimates of A, B and A ∪ B (high variance when the
    ///   overlap is small relative to the union).
    pub fn compare(&self, other: &Self) -> Result<Value, Error> {
        self.check_comparable(other)?;
        let ratio = |num: f64, den: f64| {
            if den > 0.0 {
                json!(num / den)
            } else {
                Value::Null
            }
        };
        let mut out = Vec::new();
        for a in &self.sketches {
            let Some(b) = other
                .sketches
                .iter()
                .find(|b| b.algorithm() == a.algorithm())
            else {
                continue;
            };
            // A pair whose parameters differ (e.g. bottom-k with different k)
            // is reported as incompatible instead of failing the comparison.
            let pair = || -> Result<Option<Value>, Error> {
                Ok(Some(match (a, b) {
                    (AnySketch::ExactSmallSet(x), AnySketch::ExactSmallSet(y)) => {
                        match x.intersection_size(y) {
                            None => {
                                json!({"algorithm": a.algorithm(), "status": "unavailable (capacity exceeded)"})
                            }
                            Some(i) => {
                                let (na, nb) =
                                    (x.hashes().count() as f64, y.hashes().count() as f64);
                                let i = i as f64;
                                json!({"algorithm": a.algorithm(), "status": "exact", "intersection": i,
                               "jaccard": ratio(i, na + nb - i), "containment_a_in_b": ratio(i, na),
                               "containment_b_in_a": ratio(i, nb)})
                            }
                        }
                    }
                    (AnySketch::IntervalUnion(x), AnySketch::IntervalUnion(y)) => {
                        let (na, nb) = (x.covered_bases() as f64, y.covered_bases() as f64);
                        let i = x.intersection(y).covered_bases() as f64;
                        json!({"algorithm": a.algorithm(), "status": "exact", "quantity": "covered bases",
                               "intersection": i, "jaccard": ratio(i, na + nb - i),
                               "containment_a_in_b": ratio(i, na), "containment_b_in_a": ratio(i, nb)})
                    }
                    (AnySketch::FracMinHash(x), AnySketch::FracMinHash(y)) => {
                        let scaled = x.scaled().max(y.scaled());
                        let i = x.intersection_size(y)? as f64;
                        json!({"algorithm": a.algorithm(), "status": "estimate-from-hash-sample", "scaled": scaled,
                           "sample_intersection": i, "intersection_estimate": i * scaled as f64,
                           "jaccard": x.jaccard(y)?, "containment_a_in_b": x.containment_in(y)?,
                           "containment_b_in_a": y.containment_in(x)?})
                    }
                    (AnySketch::SetSketch(x), AnySketch::SetSketch(y)) => {
                        let r = x.joint(y)?;
                        let i = r.intersection();
                        let c = |n: f64| match i {
                            Some(i) if n > 0.0 => json!((i / n).min(1.0)),
                            _ => Value::Null,
                        };
                        json!({"algorithm": a.algorithm(), "status": "joint-ml-estimate",
                               "cardinality_a": r.n_a, "cardinality_b": r.n_b,
                               "d_plus": r.d_plus, "d_minus": r.d_minus, "d_zero": r.d_zero,
                               "intersection_estimate": i, "jaccard": r.jaccard,
                               "containment_a_in_b": c(r.n_a), "containment_b_in_a": c(r.n_b)})
                    }
                    (AnySketch::ProbMinHash(x), AnySketch::ProbMinHash(y)) => {
                        let r = x.jaccard(y)?;
                        json!({"algorithm": a.algorithm(), "status": "probminhash-estimate", "m": x.m(),
                               "probability_jaccard": r.map(|v| v.0), "standard_error": r.map(|v| v.1),
                               "jaccard": Value::Null, "containment_a_in_b": Value::Null,
                               "containment_b_in_a": Value::Null})
                    }
                    (AnySketch::BottomK(x), AnySketch::BottomK(y)) => {
                        json!({"algorithm": a.algorithm(), "status": "bottom-k-estimate", "k": x.k(),
                           "jaccard": x.jaccard(y)?, "containment_a_in_b": Value::Null,
                           "containment_b_in_a": Value::Null})
                    }
                    (AnySketch::Theta(x), AnySketch::Theta(y)) => {
                        // Jaccard on the union's sample (DataSketches' Jaccard):
                        // the union keeps every hash below its theta, which is at
                        // most both input thetas, so membership is exact there.
                        let u = ThetaSketch::union(x.lg_k().min(y.lg_k()), &[x, y])?;
                        let (xs, ys): (HashSet<u64>, HashSet<u64>) =
                            (x.entries().collect(), y.entries().collect());
                        let both = u
                            .entries()
                            .filter(|h| xs.contains(h) && ys.contains(h))
                            .count();
                        let j = ratio(both as f64, u.num_retained() as f64);
                        let nu = u.estimate().value.unwrap_or(0.0);
                        let ni = both as f64 / u.theta_fraction();
                        let (na, nb) = (
                            x.estimate().value.unwrap_or(0.0),
                            y.estimate().value.unwrap_or(0.0),
                        );
                        json!({"algorithm": a.algorithm(), "status": "theta-set-operation-estimate",
                           "union_estimate": nu, "intersection_estimate": ni, "jaccard": j,
                           "containment_a_in_b": ratio(ni, na), "containment_b_in_a": ratio(ni, nb)})
                    }
                    (
                        AnySketch::ExaLogLog(_)
                        | AnySketch::HyperLogLog(_)
                        | AnySketch::UltraLogLog(_)
                        | AnySketch::HyperLogLogPlusPlus(_),
                        _,
                    ) => {
                        let mut u = a.clone();
                        u.merge(b)?;
                        match (a.estimate().value, b.estimate().value, u.estimate().value) {
                            (Some(na), Some(nb), Some(nu)) => {
                                let i = (na + nb - nu).max(0.0);
                                json!({"algorithm": a.algorithm(), "status": "inclusion-exclusion-estimate",
                                   "union_estimate": nu, "intersection_estimate": i, "jaccard": ratio(i, nu),
                                   "containment_a_in_b": ratio(i, na), "containment_b_in_a": ratio(i, nb)})
                            }
                            _ => {
                                json!({"algorithm": a.algorithm(), "status": "unavailable (estimate not available)"})
                            }
                        }
                    }
                    _ => return Ok(None),
                }))
            };
            match pair() {
                Ok(Some(v)) => out.push(v),
                Ok(None) => {}
                Err(e) => out.push(
                    json!({"algorithm": a.algorithm(), "status": format!("incompatible: {e}")}),
                ),
            }
        }
        if out.is_empty() {
            return Err(Error::Incompatible("no sketch algorithm in common".into()));
        }
        Ok(Value::Array(out))
    }

    /// Intersection (`A ∩ B`) or difference (`A \ B`) as a new set. Only
    /// sketches that represent the result exactly as a sketch of the derived
    /// set are kept:
    /// - exact small sets (unless either overflowed),
    /// - FracMinHash (on the common scaled value; abundances are dropped),
    /// - Theta (DataSketches intersection / A-not-B).
    ///
    /// Register sketches (ExaLogLog, HyperLogLog, UltraLogLog, HLL++) and
    /// bottom-k cannot represent intersections or differences and are
    /// omitted. Exact statistics of the result are unknown.
    pub fn set_operation(
        &self,
        other: &Self,
        op: SetOp,
    ) -> Result<(Self, Vec<&'static str>), Error> {
        self.check_comparable(other)?;
        let mut out = Vec::new();
        let mut omitted = Vec::new();
        for a in &self.sketches {
            let b = other
                .sketches
                .iter()
                .find(|b| b.algorithm() == a.algorithm());
            let r = match (a, b) {
                (AnySketch::ExactSmallSet(x), Some(AnySketch::ExactSmallSet(y)))
                    if !x.overflowed() && !y.overflowed() =>
                {
                    let ys: std::collections::BTreeSet<u64> = y.hashes().collect();
                    let hs: Vec<u64> = x
                        .hashes()
                        .filter(|h| ys.contains(h) == (op == SetOp::Intersection))
                        .collect();
                    Some(AnySketch::ExactSmallSet(ExactSmallSet::from_parts(
                        x.capacity(),
                        false,
                        &hs,
                    )?))
                }
                (AnySketch::FracMinHash(x), Some(AnySketch::FracMinHash(y))) => {
                    let scaled = x.scaled().max(y.scaled());
                    let (xd, yd) = (x.downsample(scaled)?, y.downsample(scaled)?);
                    let ys: std::collections::BTreeSet<u64> = yd.hashes().collect();
                    let hs: Vec<u64> = xd
                        .hashes()
                        .filter(|h| ys.contains(h) == (op == SetOp::Intersection))
                        .collect();
                    Some(AnySketch::FracMinHash(FracMinHash::from_parts(
                        scaled, &hs, None,
                    )?))
                }
                (AnySketch::IntervalUnion(x), Some(AnySketch::IntervalUnion(y))) => {
                    Some(AnySketch::IntervalUnion(match op {
                        SetOp::Intersection => x.intersection(y),
                        SetOp::Difference => x.difference(y),
                    }))
                }
                (AnySketch::Theta(x), Some(AnySketch::Theta(y))) => {
                    Some(AnySketch::Theta(match op {
                        SetOp::Intersection => x.intersection(y),
                        SetOp::Difference => x.a_not_b(y),
                    }))
                }
                _ => None,
            };
            match r {
                Some(r) => out.push(r),
                None => omitted.push(a.algorithm()),
            }
        }
        if out.is_empty() {
            return Err(Error::Incompatible(format!(
                "no sketch supports {op:?}: needs exact, fracminhash, theta or interval-union in both inputs"
            )));
        }
        let mut r = self.clone();
        r.sketches = out;
        r.forget_stats();
        r.sources.clear();
        r.parents.clear();
        r.opaque_blocks.clear();
        r.extensions = json!({});
        r.reference_identifiers = json!([]);
        Ok((r, omitted))
    }

    fn merge_rest(&mut self, other: &Self, merged: Vec<AnySketch>) {
        self.sketches = merged;
        self.stats.records += other.stats.records;
        self.stats.bases += other.stats.bases;
        self.stats.elements += other.stats.elements;
        self.stats.filtered += other.stats.filtered;
        if !other.stats_known {
            self.forget_stats();
        }
        for s in &other.sources {
            if !self.sources.iter().any(|x| x.sha256 == s.sha256) {
                self.sources.push(s.clone());
            }
        }
        for d in &other.dropped_additive {
            if !self.dropped_additive.contains(d) {
                self.dropped_additive.push(d.clone());
            }
        }
        // Opaque blocks and extensions cannot be merged meaningfully; a merge
        // result carries only what this version understands. Parents are set
        // by the caller to the direct inputs.
        self.merge_rest_metadata();
    }

    /// Set the direct parents (SHA-256 container digests) of this set.
    pub fn set_parents(&mut self, parents: Vec<String>) {
        self.parents = parents;
    }

    /// Direct parents.
    pub fn parents(&self) -> &[String] {
        &self.parents
    }

    fn metadata(&self) -> Value {
        let mut m = sqsk_format::empty_metadata(VERSION);
        m["source"] = match self.sources.as_slice() {
            [s] => source_json(s),
            _ => {
                json!({"media_type": "application/x-sqsk-merge", "inputs": self.sources.iter().map(source_json).collect::<Vec<_>>()})
            }
        };
        m["profiles"] = json!([self.profile.descriptor()]);
        m["sketch_descriptors"] = Value::Array(
            self.sketches
                .iter()
                .enumerate()
                .map(|(i, s)| {
                    json!({
                        "block_index": i,
                        "algorithm": s.algorithm(),
                        "wire_version": payload::WIRE_VERSION,
                        "parameters": s.parameters(),
                        "profile_index": 0,
                        "hash": {"algorithm": self.hasher.algorithm().name(), "seed": u64_value(self.hasher.seed()), "domain": self.hasher.domain()},
                        "default_estimator": {"id": s.estimate().estimator, "version": s.estimate().estimator_version},
                    })
                })
                .collect(),
        );
        m["extensions"] = self.extensions.clone();
        m["reference_identifiers"] = self.reference_identifiers.clone();
        m["statistics"] = if self.stats_known {
            json!({
                "exact_semantics": "exact counts over the processed input; after a merge, sums over the merged inputs, which may overlap",
                "exact": {
                    "records": u64_value(self.stats.records),
                    "bases": u64_value(self.stats.bases),
                    "elements": u64_value(self.stats.elements),
                    "filtered_elements": u64_value(self.stats.filtered),
                }
            })
        } else {
            json!({
                "exact_semantics": "unknown: the set was imported from another format or derived by a set operation",
                "exact": Value::Null,
            })
        };
        m["provenance"] = json!({"producer": "sqsk", "producer_version": VERSION, "parents": self.parents,
                                 "parents_semantics": "SHA-256 footer digests of the direct input containers",
                                 "observation_scope": self.observation_scope(),
                                 "observation_scope_semantics": "SHA-256 digests of the source bytes observed; null if unknown"});
        if !self.dropped_additive.is_empty() {
            m["provenance"]["dropped_additive"] = json!(self.dropped_additive);
        }
        m
    }

    /// Serialize as an `.sqsk` container.
    pub fn to_bytes(&self, codec: Codec) -> Result<Vec<u8>, Error> {
        let blocks = self
            .sketches
            .iter()
            .map(|s| Block {
                block_type: s.block_type(),
                profile_id: 0,
                codec,
                flags: BLOCK_FLAG_REQUIRED,
                payload: s.encode(),
            })
            .chain(self.opaque_blocks.iter().cloned())
            .collect();
        Ok(Container {
            metadata: self.metadata(),
            blocks,
        }
        .encode()?)
    }

    /// Restore from `.sqsk` bytes, verifying every checksum. Descriptors are
    /// matched by directory index. Unknown optional blocks with a known codec
    /// and the metadata `extensions` are kept so that a copy preserves them.
    pub fn from_bytes(bytes: &[u8]) -> Result<Self, Error> {
        let mut r = sqsk_format::Reader::open(std::io::Cursor::new(bytes), Limits::default())?;
        r.verify_footer()?;
        let m = r.metadata().clone();
        let bad = |s: &str| Error::Format(sqsk_format::FormatError::Metadata(s.into()));
        let profiles = m["profiles"].as_array().ok_or_else(|| bad("profiles"))?;
        if profiles.len() != 1 {
            return Err(bad("exactly one profile is supported in this version"));
        }
        let profile = profile_from_descriptor(&profiles[0])
            .ok_or_else(|| bad("unsupported profile descriptor"))?;
        let descs = m["sketch_descriptors"]
            .as_array()
            .ok_or_else(|| bad("sketch_descriptors"))?;
        let first = descs.first().ok_or_else(|| bad("no sketch descriptors"))?;
        let hash = HashAlgorithm::from_name(first["hash"]["algorithm"].as_str().unwrap_or(""))
            .ok_or_else(|| bad("unknown hash algorithm"))?;
        let seed = parse_u64(&first["hash"]["seed"]).ok_or_else(|| bad("hash seed"))?;
        let hasher = ElementHasher::new(hash, seed, &profile.hash_domain())
            .map_err(|e| bad(&e.to_string()))?;
        if first["hash"]["domain"].as_str() != Some(hasher.domain()) {
            return Err(bad("hash domain does not match profile"));
        }
        let mut sketches = Vec::new();
        let mut opaque_blocks = Vec::new();
        let entries = r.entries().to_vec();
        for (i, e) in entries.iter().enumerate() {
            let codec = Codec::from_id(e.codec_id);
            let known_type = matches!(
                e.block_type,
                block_type::EXALOGLOG_PACKED
                    | block_type::HYPERLOGLOG
                    | block_type::ULTRALOGLOG
                    | block_type::FRACMINHASH
                    | block_type::THETA
                    | block_type::HYPERLOGLOG_PLUS_PLUS
                    | block_type::BOTTOM_K
                    | block_type::SETSKETCH1
                    | block_type::SETSKETCH2
                    | block_type::COUNT_MIN
                    | block_type::SPACE_SAVING
                    | block_type::PROBMINHASH
                    | block_type::EXACT_SMALL_SET
                    | block_type::INTERVAL_UNION
            );
            match (codec, known_type) {
                (Some(_), true) => {
                    let payload = r.read_block(i)?;
                    let s = AnySketch::decode(e.block_type, &payload)?
                        .ok_or_else(|| bad("unknown block"))?;
                    let d = descs
                        .iter()
                        .find(|d| d["block_index"].as_u64() == Some(i as u64))
                        .ok_or_else(|| bad("block without descriptor"))?;
                    if d["algorithm"].as_str() != Some(s.algorithm())
                        || d["hash"] != first["hash"]
                        // Compare canonical forms: RFC 8785 writes 20.0 as 20,
                        // which parses back as an integer.
                        || defining_parameters(&d["parameters"])
                            != defining_parameters(&s.parameters())
                    {
                        return Err(bad("descriptor does not match block"));
                    }
                    sketches.push(s);
                }
                _ if e.is_required() => return Err(bad("unsupported required block")),
                (Some(codec), false) => {
                    let payload = r.read_block(i)?;
                    opaque_blocks.push(Block {
                        block_type: e.block_type,
                        profile_id: e.profile_id,
                        codec,
                        flags: e.flags,
                        payload,
                    });
                }
                (None, _) => {} // optional block with an unknown codec cannot be carried
            }
        }
        if sketches.len() != descs.len() {
            return Err(bad("descriptor count does not match sketch blocks"));
        }
        let ex = &m["statistics"]["exact"];
        let stats_known = !ex.is_null();
        let get = |k: &str| {
            if stats_known {
                parse_u64(&ex[k]).ok_or_else(|| bad("statistics.exact"))
            } else {
                Ok(0)
            }
        };
        let stats = ExtractionStats {
            records: get("records")?,
            bases: get("bases")?,
            elements: get("elements")?,
            filtered: get("filtered_elements")?,
        };
        let src = &m["source"];
        let sources = match src.get("inputs").and_then(Value::as_array) {
            Some(list) => list.iter().filter_map(source_from_json).collect(),
            None => source_from_json(src).into_iter().collect(),
        };
        let dropped_additive = m["provenance"]["dropped_additive"]
            .as_array()
            .map(|a| {
                a.iter()
                    .filter_map(|x| x.as_str().map(String::from))
                    .collect()
            })
            .unwrap_or_default();
        let parents = m["provenance"]["parents"]
            .as_array()
            .map(|a| {
                a.iter()
                    .filter_map(|x| x.as_str().map(String::from))
                    .collect()
            })
            .unwrap_or_default();
        Ok(Self {
            profile,
            hasher,
            sketches,
            stats,
            stats_known,
            sources,
            parents,
            dropped_additive,
            opaque_blocks,
            extensions: m["extensions"].clone(),
            reference_identifiers: m["reference_identifiers"].clone(),
        })
    }

    /// JSON summary of statistics and estimates.
    pub fn summary(&self) -> Value {
        json!({
            "profile": self.profile.descriptor()["profile_id"],
            "hash_domain": self.hasher.domain(),
            "exact": if self.stats_known {
                json!({"records": self.stats.records, "bases": self.stats.bases, "elements": self.stats.elements, "filtered_elements": self.stats.filtered})
            } else {
                Value::Null
            },
            "estimates": self.sketches.iter().map(|s| estimate_json(s.algorithm(), &s.estimate())).collect::<Vec<_>>(),
        })
    }
}

/// Descriptor parameters that define the sketch, in canonical form, for the
/// descriptor/block consistency check. Derived informational values
/// (`theoretical_rse`) are left out: they involve platform `ln`/`exp`, so a
/// file written on one platform must not be rejected on another. Canonical
/// form also equates `20.0` with `20` (RFC 8785).
fn defining_parameters(v: &Value) -> Option<Vec<u8>> {
    let mut v = v.clone();
    if let Some(o) = v.as_object_mut() {
        o.remove("theoretical_rse");
    }
    sqsk_format::canonical_json::to_canonical(&v).ok()
}

fn source_json(s: &SourceInfo) -> Value {
    let mut v = json!({"media_type": s.media_type, "compression": s.compression, "byte_length": u64_value(s.byte_length),
                       "sha256": s.sha256, "logical_digest": null, "accessions": []});
    if let Some(n) = &s.name {
        v["name"] = json!(n);
    }
    if let Some(f) = &s.record_filter {
        v["record_filter"] = json!(f);
    }
    v
}

/// Canonical text of a non-default record filter.
fn filter_text(f: &sqsk_alignment::Filter) -> Option<String> {
    let mut parts = Vec::new();
    if f.exclude_duplicates {
        parts.push("exclude-duplicates".to_string());
    }
    if f.exclude_qcfail {
        parts.push("exclude-qcfail".to_string());
    }
    if f.min_mapq > 0 {
        parts.push(format!("min-mapq={}", f.min_mapq));
    }
    if let Some(rg) = &f.read_group {
        parts.push(format!("read-group={rg}"));
    }
    (!parts.is_empty()).then(|| parts.join(","))
}

fn source_from_json(v: &Value) -> Option<SourceInfo> {
    Some(SourceInfo {
        media_type: v["media_type"].as_str()?.into(),
        compression: v["compression"].as_str()?.into(),
        byte_length: parse_u64(&v["byte_length"])?,
        sha256: v["sha256"].as_str()?.into(),
        name: v.get("name").and_then(Value::as_str).map(String::from),
        record_filter: v
            .get("record_filter")
            .and_then(Value::as_str)
            .map(String::from),
    })
}

fn profile_from_descriptor(d: &Value) -> Option<Profile> {
    let p = match d["profile_id"].as_str()? {
        "dna-kmer" => Profile::DnaKmer {
            k: d["parameters"]["k"].as_u64()? as usize,
            canonical: d["parameters"]["canonical"].as_bool()?,
            u_policy: u_policy(d)?,
        },
        "read-sequence" => Profile::ReadSequence {
            u_policy: u_policy(d)?,
        },
        "sourmash-dna" => Profile::SourmashDna {
            k: d["parameters"]["k"].as_u64()? as usize,
        },
        "read-id" => Profile::ReadId {
            namespace: d["parameters"]["namespace"].as_str()?.into(),
            split_mate_suffix: d["parameters"]["split_mate_suffix"].as_bool()?,
        },
        id @ ("variant-allele" | "variant-genotype" | "variant-vrs") => {
            let reference = match &d["parameters"]["reference_sha256"] {
                Value::Null => None,
                v => Some(v.as_str()?.to_string()),
            };
            if id == "variant-vrs" {
                Profile::VariantVrs { reference }
            } else if id == "variant-allele" {
                Profile::VariantAllele { reference }
            } else {
                Profile::VariantGenotype { reference }
            }
        }
        "interval" => Profile::Interval,
        "rna-kmer" => Profile::RnaKmer {
            k: d["parameters"]["k"].as_u64()? as usize,
            canonical: d["parameters"]["canonical"].as_bool()?,
            t_to_u: d["parameters"]["t_to_u"].as_bool()?,
        },
        "protein-kmer" => Profile::ProteinKmer {
            k: d["parameters"]["k"].as_u64()? as usize,
        },
        "translated-kmer" => Profile::TranslatedKmer {
            k: d["parameters"]["k"].as_u64()? as usize,
        },
        "fragment" => Profile::Fragment,
        "alignment-record" => Profile::AlignmentRecord,
        "variant-sv" => Profile::VariantSv,
        "annotation-feature" => Profile::AnnotationFeature {
            feature_type: d["parameters"]["feature_type"].as_str()?.into(),
        },
        "alignment-position" => Profile::AlignmentPosition {
            anchor: match d["parameters"]["anchor"].as_str()? {
                "leftmost" => sqsk_profile::Anchor::Leftmost,
                "five-prime" => sqsk_profile::Anchor::FivePrime,
                _ => return None,
            },
        },
        _ => return None,
    };
    // The descriptor must be exactly what this version would write.
    (p.validate().is_ok() && &p.descriptor() == d).then_some(p)
}

fn u_policy(d: &Value) -> Option<UPolicy> {
    match d["normalization_rules"]["u_policy"].as_str()? {
        "convert-to-T" => Some(UPolicy::ToT),
        "reject" => Some(UPolicy::Reject),
        _ => None,
    }
}

/// Estimate as JSON.
pub fn estimate_json(algorithm: &str, e: &Estimate) -> Value {
    json!({
        "algorithm": algorithm,
        "estimator": e.estimator,
        "estimator_version": e.estimator_version,
        "status": format!("{:?}", e.status),
        "value": e.value,
        "standard_error": e.uncertainty.map(|u| u.standard_error),
        "interval": e.uncertainty.map(|u| json!({"lower": u.lower, "upper": u.upper, "level": u.level, "method": u.method})),
        "iterations": e.iterations,
    })
}
