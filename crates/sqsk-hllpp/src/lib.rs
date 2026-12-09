//! HyperLogLog++ (Heule, Nunkesser and Hall, "HyperLogLog in practice",
//! EDBT 2013) with the sparse representation, empirical bias correction and
//! linear-counting thresholds. Behaviour follows Google's zetasketch 0.1.0,
//! which is the parity reference; the bias tables are taken from it (see NOTICE).
//!
//! Sparse mode keeps encoded sparse values (sparse precision `sp`). New
//! values go to a buffer, which is merged into the sorted, difference-encoded
//! data once it holds more than `m/4` values. When the varint-encoded data
//! exceeds `3m/4` bytes the sketch converts to `m = 2^p` one-byte registers.

#![forbid(unsafe_code)]

mod data;

use sqsk_types::{
    Cardinality, Estimate, EstimateStatus, InsertHash, Mergeable, Sketch, SketchError,
    relative_interval,
};
use std::collections::BTreeSet;

/// Smallest normal precision.
pub const MIN_P: u8 = 10;
/// Largest normal precision.
pub const MAX_P: u8 = 24;
/// Largest sparse precision.
pub const MAX_SP: u8 = 25;

const RHOW_BITS: u32 = 6;

/// Representation.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Repr {
    /// Sparse: flushed sorted deduplicated values, and the unflushed buffer.
    Sparse {
        /// Flushed values (sorted, deduplicated).
        data: Vec<u32>,
        /// Buffered values.
        buffer: BTreeSet<u32>,
    },
    /// Normal: `2^p` registers.
    Normal(Vec<u8>),
}

/// HyperLogLog++ sketch.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HyperLogLogPlusPlus {
    p: u8,
    sp: u8,
    repr: Repr,
}

fn rho_w(value: u64, bits: u32) -> u8 {
    let w = value.wrapping_shl(64 - bits);
    if w == 0 {
        (bits + 1) as u8
    } else {
        (w.leading_zeros() + 1) as u8
    }
}

fn varint_len(v: u32) -> usize {
    match v {
        0..=0x7f => 1,
        0x80..=0x3fff => 2,
        0x4000..=0x1f_ffff => 3,
        0x20_0000..=0xfff_ffff => 4,
        _ => 5,
    }
}

impl HyperLogLogPlusPlus {
    /// New sketch with normal precision `p` and sparse precision `sp`
    /// (`p <= sp <= 25`; zetasketch's default is `sp = p + 5`).
    pub fn new(p: u8, sp: u8) -> Result<Self, SketchError> {
        if !(MIN_P..=MAX_P).contains(&p) || !(p..=MAX_SP).contains(&sp) {
            return Err(SketchError::InvalidParameter(format!(
                "precisions p = {p}, sp = {sp} outside {MIN_P} <= p <= {MAX_P}, p <= sp <= {MAX_SP}"
            )));
        }
        Ok(Self {
            p,
            sp,
            repr: Repr::Sparse {
                data: Vec::new(),
                buffer: BTreeSet::new(),
            },
        })
    }

    /// Restore from parts, validating the representation.
    pub fn from_parts(p: u8, sp: u8, repr: Repr) -> Result<Self, SketchError> {
        let mut s = Self::new(p, sp)?;
        match &repr {
            Repr::Normal(r) => {
                if r.len() != 1 << p || r.iter().any(|&v| v > 65 - p) {
                    return Err(SketchError::InvalidState("invalid normal registers".into()));
                }
            }
            Repr::Sparse { data, buffer } => {
                if data.windows(2).any(|w| w[0] >= w[1]) {
                    return Err(SketchError::InvalidState(
                        "sparse data not strictly increasing".into(),
                    ));
                }
                if s.dedupe(data.iter().copied()).len() != data.len() {
                    return Err(SketchError::InvalidState(
                        "sparse data not deduplicated".into(),
                    ));
                }
                if data.iter().chain(buffer).any(|&v| !s.valid_sparse(v)) {
                    return Err(SketchError::InvalidState("invalid sparse value".into()));
                }
                if buffer.len() > s.max_buffer() || s.data_bytes(data) > s.max_sparse_bytes() {
                    return Err(SketchError::InvalidState(
                        "sparse representation over its limits".into(),
                    ));
                }
            }
        }
        s.repr = repr;
        Ok(s)
    }

    /// Normal precision.
    pub fn p(&self) -> u8 {
        self.p
    }

    /// Sparse precision.
    pub fn sp(&self) -> u8 {
        self.sp
    }

    /// Representation.
    pub fn repr(&self) -> &Repr {
        &self.repr
    }

    fn m(&self) -> usize {
        1 << self.p
    }

    fn max_buffer(&self) -> usize {
        self.m() / 4
    }

    fn max_sparse_bytes(&self) -> usize {
        self.m() * 3 / 4
    }

    fn flag(&self) -> u32 {
        1 << u32::from(self.sp).max(u32::from(self.p) + RHOW_BITS)
    }

    fn valid_sparse(&self, v: u32) -> bool {
        let f = self.flag();
        if v & f == 0 {
            v < (1 << self.sp) && v & ((1 << (self.sp - self.p)) - 1) != 0
        } else {
            let rest = v ^ f;
            rest >> RHOW_BITS < (1 << self.p) && {
                let r = rest & ((1 << RHOW_BITS) - 1);
                r >= 1 && r <= u32::from(64 - self.sp) + 1
            }
        }
    }

    fn encode(&self, hash: u64) -> u32 {
        let idx = (hash >> (64 - u32::from(self.sp))) as u32;
        let rho = u32::from(rho_w(hash, 64 - u32::from(self.sp)));
        let mask = (1u32 << (self.sp - self.p)) - 1;
        if idx & mask != 0 {
            idx
        } else {
            self.flag() | (idx >> (self.sp - self.p)) << RHOW_BITS | rho
        }
    }

    fn sparse_index(&self, v: u32) -> u32 {
        let f = self.flag();
        if v & f == 0 {
            v
        } else {
            ((v ^ f) >> RHOW_BITS) << (self.sp - self.p)
        }
    }

    fn normal_index_rho(&self, v: u32) -> (usize, u8) {
        let f = self.flag();
        let d = u32::from(self.sp - self.p);
        if v & f == 0 {
            ((v >> d) as usize, rho_w(u64::from(v), d))
        } else {
            (
                ((v ^ f) >> RHOW_BITS) as usize,
                ((v & ((1 << RHOW_BITS) - 1)) + d) as u8,
            )
        }
    }

    /// zetasketch `dedupe` over sorted values: one value per sparse index (the largest).
    fn dedupe(&self, sorted: impl Iterator<Item = u32>) -> Vec<u32> {
        let mut out: Vec<u32> = Vec::new();
        for v in sorted {
            match out.last_mut() {
                Some(last) if self.sparse_index(*last) == self.sparse_index(v) => {
                    *last = (*last).max(v)
                }
                _ => out.push(v),
            }
        }
        out
    }

    fn data_bytes(&self, data: &[u32]) -> usize {
        let mut last = 0u32;
        data.iter()
            .map(|&v| {
                let n = varint_len(v - last);
                last = v;
                n
            })
            .sum()
    }

    fn merged(&self, data: &[u32], buffer: &BTreeSet<u32>) -> Vec<u32> {
        let mut all: Vec<u32> = data.iter().chain(buffer).copied().collect();
        all.sort_unstable();
        self.dedupe(all.into_iter())
    }

    fn normalize(&mut self) {
        if let Repr::Sparse { data, buffer } = &self.repr {
            let mut regs = vec![0u8; self.m()];
            for v in self.merged(data, buffer) {
                let (i, r) = self.normal_index_rho(v);
                regs[i] = regs[i].max(r);
            }
            self.repr = Repr::Normal(regs);
        }
    }

    fn update_representation(&mut self) {
        let (max_buffer, max_bytes) = (self.max_buffer(), self.max_sparse_bytes());
        let needs_flush =
            matches!(&self.repr, Repr::Sparse { buffer, .. } if buffer.len() > max_buffer);
        if needs_flush && let Repr::Sparse { data, buffer } = &self.repr {
            let merged = self.merged(data, buffer);
            self.repr = Repr::Sparse {
                data: merged,
                buffer: BTreeSet::new(),
            };
        }
        if let Repr::Sparse { data, .. } = &self.repr
            && self.data_bytes(data) > max_bytes
        {
            self.normalize();
        }
    }

    /// Insert a 64-bit hash.
    pub fn add(&mut self, hash: u64) {
        let p = u32::from(self.p);
        match &mut self.repr {
            Repr::Normal(regs) => {
                let i = (hash >> (64 - p)) as usize;
                regs[i] = regs[i].max(rho_w(hash, 64 - p));
            }
            Repr::Sparse { .. } => {
                let v = self.encode(hash);
                if let Repr::Sparse { buffer, .. } = &mut self.repr {
                    buffer.insert(v);
                }
                self.update_representation();
            }
        }
    }

    /// zetasketch estimate (rounded to an integer, as zetasketch returns it).
    pub fn estimate(&self) -> Estimate {
        let mut est = Estimate {
            value: None,
            status: EstimateStatus::Ok,
            estimator: "hyperloglogplusplus",
            estimator_version: 1,
            uncertainty: None,
            iterations: None,
        };
        let n = match &self.repr {
            Repr::Sparse { data, buffer } => {
                let size = self.merged(data, buffer).len() as f64;
                if size == 0.0 {
                    est.status = EstimateStatus::Empty;
                    est.value = Some(0.0);
                    return est;
                }
                let buckets = (1u64 << self.sp) as f64;
                (buckets * (buckets / (buckets - size)).ln()).round()
            }
            Repr::Normal(regs) => normal_estimate(self.p, regs),
        };
        est.value = Some(n);
        est.uncertainty = Some(relative_interval(
            n,
            1.04 / (self.m() as f64).sqrt(),
            0.95,
            "asymptotic-theoretical-rse",
        ));
        est
    }
}

fn normal_estimate(p: u8, regs: &[u8]) -> f64 {
    let m = regs.len() as f64;
    let mut zeros = 0usize;
    let mut sum = 0.0;
    for &v in regs {
        zeros += usize::from(v == 0);
        sum += 1.0 / (1u64 << v) as f64;
    }
    if zeros > 0 {
        let h = m * (m / zeros as f64).ln();
        if h <= linear_counting_threshold(p) {
            return h.round();
        }
    }
    let alpha = 0.7213 / (1.0 + 1.079 / m);
    let e = alpha * m * m / sum;
    (e - estimate_bias(e, p)).round()
}

fn linear_counting_threshold(p: u8) -> f64 {
    const T: [u32; 9] = [900, 1800, 3100, 6500, 11500, 20000, 50000, 120000, 350000];
    match p {
        10..=18 => f64::from(T[usize::from(p - 10)]),
        _ => (5 * (1u64 << p) / 2) as f64,
    }
}

/// Weighted 6-nearest-neighbour bias interpolation of zetasketch `Data.estimateBias`.
fn estimate_bias(e: f64, p: u8) -> f64 {
    if !(10..=18).contains(&p) {
        return 0.0;
    }
    let means = data::MEAN_DATA[usize::from(p - 10)];
    let biases = data::BIAS_DATA[usize::from(p - 10)];
    if e < means[0] || e > means[means.len() - 1] {
        return 0.0;
    }
    let index = means.partition_point(|&x| x < e);
    let k = 6;
    let bottom = index.saturating_sub(k);
    let top = if index > means.len() - k {
        means.len()
    } else {
        index + k
    };
    let mut c: Vec<(f64, f64)> = (bottom..top)
        .map(|i| ((means[i] - e).powi(2), biases[i]))
        .collect();
    c.sort_by(|a, b| a.0.total_cmp(&b.0)); // stable, like Collections.sort
    c.truncate(k);
    if c[0].0 == 0.0 {
        return c[0].1;
    }
    let (mut s, mut w) = (0.0, 0.0);
    for (d, b) in c {
        w += 1.0 / d;
        s += b / d;
    }
    s / w
}

impl Sketch for HyperLogLogPlusPlus {
    fn algorithm(&self) -> &'static str {
        "hyperloglogplusplus"
    }
}

impl InsertHash for HyperLogLogPlusPlus {
    fn insert_hash(&mut self, hash: u64) {
        self.add(hash);
    }
}

impl Cardinality for HyperLogLogPlusPlus {
    fn estimate_cardinality(&self) -> Estimate {
        self.estimate()
    }
}

impl Mergeable for HyperLogLogPlusPlus {
    /// Union of sketches with identical precisions (zetasketch merge semantics
    /// for equal encodings).
    fn merge(&mut self, other: &Self) -> Result<(), SketchError> {
        if (self.p, self.sp) != (other.p, other.sp) {
            return Err(SketchError::Incompatible(
                "HyperLogLog++ precisions differ".into(),
            ));
        }
        match (&self.repr, &other.repr) {
            (
                Repr::Sparse { data, buffer },
                Repr::Sparse {
                    data: d2,
                    buffer: b2,
                },
            ) => {
                let mut all: Vec<u32> = self.merged(data, buffer);
                all.extend(self.merged(d2, b2));
                all.sort_unstable();
                let merged = self.dedupe(all.into_iter());
                self.repr = Repr::Sparse {
                    data: merged,
                    buffer: BTreeSet::new(),
                };
                self.update_representation();
            }
            _ => {
                let mut o = other.clone();
                o.normalize();
                self.normalize();
                if let (Repr::Normal(a), Repr::Normal(b)) = (&mut self.repr, &o.repr) {
                    for (x, &y) in a.iter_mut().zip(b) {
                        *x = (*x).max(y);
                    }
                }
            }
        }
        Ok(())
    }
}
