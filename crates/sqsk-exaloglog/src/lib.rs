//! ExaLogLog (ELL) distinct counting.
//!
//! Implemented independently from the published description: O. Ertl,
//! "ExaLogLog: Space-Efficient and Practical Approximate Distinct Counting up
//! to the Exa-Scale", EDBT 2025, arXiv:2402.13726. Equation and algorithm
//! numbers in comments refer to that paper.
//!
//! A sketch has parameters `t` (update-value refinement), `d` (history bits)
//! and `p` (precision, `m = 2^p` registers of `6 + t + d` bits each).

#![forbid(unsafe_code)]

mod estimate;
mod martingale;

pub use estimate::{MlCoefficients, bias_correction_constant, mvp_ml, solve_ml, theoretical_rse};
pub use martingale::MartingaleExaLogLog;

use sqsk_types::{Cardinality, Estimate, InsertHash, Mergeable, Sketch, SketchError};
use std::collections::BTreeSet;

/// Token parameter `v`: hash tokens keep `v` low hash bits plus a 6-bit NLZ,
/// so they fit 32 bits. Sparse mode therefore requires `p + t <= 26`.
pub const TOKEN_V: u32 = 26;

/// Smallest supported precision.
pub const MIN_P: u8 = 2;

/// Validated ExaLogLog parameters.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct ExaLogLogConfig {
    t: u8,
    d: u8,
    p: u8,
}

impl ExaLogLogConfig {
    /// Validate a parameter triple: `p >= 2`, `p + t <= 26`, `6 + t + d <= 64`.
    pub fn new(t: u8, d: u8, p: u8) -> Result<Self, SketchError> {
        if p < MIN_P {
            return Err(SketchError::InvalidParameter(format!("p = {p} < {MIN_P}")));
        }
        if u32::from(p) + u32::from(t) > TOKEN_V {
            return Err(SketchError::InvalidParameter(format!(
                "p + t = {} > {TOKEN_V}",
                u32::from(p) + u32::from(t)
            )));
        }
        if 6 + u32::from(t) + u32::from(d) > 64 {
            return Err(SketchError::InvalidParameter(format!(
                "register width 6 + {t} + {d} > 64"
            )));
        }
        Ok(Self { t, d, p })
    }

    /// Default configuration ELL(2, 20) with p = 11: 28-bit registers
    /// (7 KiB packed), MVP 3.67, theoretical asymptotic ML RSE 0.80 %.
    pub fn default_dense() -> Self {
        Self { t: 2, d: 20, p: 11 }
    }

    /// `t` parameter.
    pub fn t(&self) -> u8 {
        self.t
    }
    /// `d` parameter.
    pub fn d(&self) -> u8 {
        self.d
    }
    /// Precision `p`.
    pub fn p(&self) -> u8 {
        self.p
    }
    /// Number of registers `m = 2^p`.
    pub fn register_count(&self) -> usize {
        1usize << self.p
    }
    /// Register width `6 + t + d` bits.
    pub fn register_width(&self) -> u32 {
        6 + u32::from(self.t) + u32::from(self.d)
    }
    /// Largest possible update value `(65 - p - t) * 2^t`.
    pub fn max_update_value(&self) -> u64 {
        (65 - u64::from(self.p) - u64::from(self.t)) << self.t
    }
    /// Size of the densely packed register array in bytes.
    pub fn packed_len(&self) -> usize {
        (self.register_count() * self.register_width() as usize).div_ceil(8)
    }
    /// Exponent function phi(k) = min(t + 1 + floor((k-1)/2^t), 64 - p), eq. (9).
    pub(crate) fn phi(&self, k: u64) -> u32 {
        let v = u64::from(self.t) + 1 + ((k - 1) >> self.t);
        v.min(64 - u64::from(self.p)) as u32
    }
}

/// Internal representation.
#[derive(Debug, Clone, PartialEq, Eq)]
enum Repr {
    /// Distinct 32-bit hash tokens (paper section 4.3).
    Sparse(BTreeSet<u32>),
    /// One register per `u64` (aligned in-memory representation).
    Dense(Vec<u64>),
}

/// ExaLogLog sketch.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ExaLogLog {
    cfg: ExaLogLogConfig,
    repr: Repr,
}

/// Convert a 64-bit hash into a 32-bit token (low `v` bits and NLZ of the rest).
pub fn hash_to_token(hash: u64) -> u32 {
    let low_mask = (1u64 << TOKEN_V) - 1;
    let nlz = (hash | low_mask).leading_zeros();
    (((hash & low_mask) << 6) as u32) | nlz
}

/// Reconstruct a representative 64-bit hash from a token. Inserting it yields
/// exactly the same state as the original hash for all `p + t <= v`.
pub fn token_to_hash(token: u32) -> u64 {
    let nlz = u64::from(token & 63);
    let low = u64::from(token >> 6);
    // 2^(64 - nlz) - 2^v + low, computed modulo 2^64.
    let high = if nlz == 0 { 0u64 } else { 1u64 << (64 - nlz) };
    high.wrapping_sub(1u64 << TOKEN_V).wrapping_add(low)
}

impl ExaLogLog {
    /// New empty sketch in sparse mode.
    pub fn new(cfg: ExaLogLogConfig) -> Self {
        Self {
            cfg,
            repr: Repr::Sparse(BTreeSet::new()),
        }
    }

    /// New empty sketch that starts directly in dense mode.
    pub fn new_dense(cfg: ExaLogLogConfig) -> Self {
        Self {
            cfg,
            repr: Repr::Dense(vec![0; cfg.register_count()]),
        }
    }

    /// Configuration.
    pub fn config(&self) -> ExaLogLogConfig {
        self.cfg
    }

    /// Whether the sketch is in sparse (token) mode.
    pub fn is_sparse(&self) -> bool {
        matches!(self.repr, Repr::Sparse(_))
    }

    /// Whether no element was inserted.
    pub fn is_empty(&self) -> bool {
        match &self.repr {
            Repr::Sparse(s) => s.is_empty(),
            Repr::Dense(r) => r.iter().all(|&x| x == 0),
        }
    }

    /// Switch to dense mode (no information is lost).
    pub fn densify(&mut self) {
        if let Repr::Sparse(tokens) = &self.repr {
            let mut regs = vec![0u64; self.cfg.register_count()];
            for &tok in tokens {
                update_register(&self.cfg, &mut regs, token_to_hash(tok));
            }
            self.repr = Repr::Dense(regs);
        }
    }

    /// Registers (densified copy when sparse).
    pub fn registers(&self) -> Vec<u64> {
        match &self.repr {
            Repr::Dense(r) => r.clone(),
            Repr::Sparse(_) => {
                let mut c = self.clone();
                c.densify();
                c.registers()
            }
        }
    }

    /// Nonzero registers of a sparse sketch, keyed by index (no full allocation).
    fn sparse_registers(&self) -> std::collections::BTreeMap<usize, u64> {
        let mut map = std::collections::BTreeMap::new();
        if let Repr::Sparse(tokens) = &self.repr {
            let index_mask = ((1u64 << self.cfg.p) - 1) << self.cfg.t;
            for &tok in tokens {
                let h = token_to_hash(tok);
                let idx = ((h & index_mask) >> self.cfg.t) as usize;
                // Insert into a one-register view: clearing the index bits maps
                // the hash to register 0 without changing its update value.
                let one = [map.get(&idx).copied().unwrap_or(0)];
                let (_, new) = updated_register(&self.cfg, &one, h & !index_mask);
                map.insert(idx, new);
            }
        }
        map
    }

    /// Whether `tokens` distinct tokens are stored sparsely (below the dense break-even).
    pub fn is_sparse_size(cfg: &ExaLogLogConfig, tokens: usize) -> bool {
        tokens * 4 < cfg.packed_len()
    }

    /// Sparse tokens, if in sparse mode.
    pub fn tokens(&self) -> Option<Vec<u32>> {
        match &self.repr {
            Repr::Sparse(s) => Some(s.iter().copied().collect()),
            Repr::Dense(_) => None,
        }
    }

    /// Restore a sparse sketch from tokens.
    pub fn from_tokens(cfg: ExaLogLogConfig, tokens: &[u32]) -> Result<Self, SketchError> {
        for &t in tokens {
            if (t & 63) > 64 - TOKEN_V {
                return Err(SketchError::InvalidState(format!(
                    "token {t:#x} has invalid NLZ"
                )));
            }
        }
        let mut s = Self {
            cfg,
            repr: Repr::Sparse(tokens.iter().copied().collect()),
        };
        s.maybe_densify();
        Ok(s)
    }

    /// Restore a dense sketch from registers, validating every register.
    pub fn from_registers(cfg: ExaLogLogConfig, registers: Vec<u64>) -> Result<Self, SketchError> {
        if registers.len() != cfg.register_count() {
            return Err(SketchError::InvalidState(format!(
                "expected {} registers, got {}",
                cfg.register_count(),
                registers.len()
            )));
        }
        for (i, &r) in registers.iter().enumerate() {
            validate_register(&cfg, r)
                .map_err(|e| SketchError::InvalidState(format!("register {i}: {e}")))?;
        }
        Ok(Self {
            cfg,
            repr: Repr::Dense(registers),
        })
    }

    /// Pack registers into a little-endian bit array of `packed_len()` bytes.
    pub fn to_packed_bytes(&self) -> Vec<u8> {
        let regs = self.registers();
        let w = self.cfg.register_width() as usize;
        let mut out = vec![0u8; self.cfg.packed_len()];
        for (i, &r) in regs.iter().enumerate() {
            let mut bit = i * w;
            let mut val = r;
            let mut left = w;
            while left > 0 {
                let byte = bit / 8;
                let off = bit % 8;
                let take = (8 - off).min(left);
                out[byte] |= ((val & ((1u64 << take) - 1)) as u8) << off;
                val >>= take;
                bit += take;
                left -= take;
            }
        }
        out
    }

    /// Restore from packed bytes produced by [`Self::to_packed_bytes`].
    pub fn from_packed_bytes(cfg: ExaLogLogConfig, bytes: &[u8]) -> Result<Self, SketchError> {
        if bytes.len() != cfg.packed_len() {
            return Err(SketchError::InvalidState(format!(
                "expected {} bytes, got {}",
                cfg.packed_len(),
                bytes.len()
            )));
        }
        let w = cfg.register_width() as usize;
        let mut regs = vec![0u64; cfg.register_count()];
        for (i, reg) in regs.iter_mut().enumerate() {
            let mut bit = i * w;
            let mut got = 0usize;
            let mut val = 0u64;
            while got < w {
                let byte = bit / 8;
                let off = bit % 8;
                let take = (8 - off).min(w - got);
                let chunk = (u64::from(bytes[byte]) >> off) & ((1u64 << take) - 1);
                val |= chunk << got;
                got += take;
                bit += take;
            }
            *reg = val;
        }
        // Padding bits after the last register must be zero.
        let used = cfg.register_count() * w;
        if !used.is_multiple_of(8) && (bytes[bytes.len() - 1] >> (used % 8)) != 0 {
            return Err(SketchError::InvalidState("nonzero padding bits".into()));
        }
        Self::from_registers(cfg, regs)
    }

    fn maybe_densify(&mut self) {
        if let Repr::Sparse(s) = &self.repr {
            // Break-even: 4 bytes per token versus the packed dense array.
            if !Self::is_sparse_size(&self.cfg, s.len()) {
                self.densify();
            }
        }
    }

    /// Insert a 64-bit hash (Algorithm 2).
    pub fn add(&mut self, hash: u64) {
        match &mut self.repr {
            Repr::Dense(regs) => update_register(&self.cfg, regs, hash),
            Repr::Sparse(s) => {
                s.insert(hash_to_token(hash));
                self.maybe_densify();
            }
        }
    }

    /// Reduce to parameters `(t, d', p')` with `d' <= d`, `p' <= p`
    /// (Algorithm 6). The result equals sketching the same data directly with
    /// the reduced parameters.
    pub fn reduce(&self, d: u8, p: u8) -> Result<Self, SketchError> {
        if d > self.cfg.d || p > self.cfg.p {
            return Err(SketchError::InvalidParameter(
                "reduction cannot increase d or p".into(),
            ));
        }
        let to = ExaLogLogConfig::new(self.cfg.t, d, p)?;
        if let Repr::Sparse(s) = &self.repr {
            let tokens: Vec<u32> = s.iter().copied().collect();
            return Self::from_tokens(to, &tokens);
        }
        let regs = self.registers();
        Ok(Self {
            cfg: to,
            repr: Repr::Dense(reduce_registers(&self.cfg, &regs, &to)),
        })
    }

    /// Diagnostics on register occupancy.
    pub fn diagnostics(&self) -> Diagnostics {
        let regs = self.registers();
        let max_u = self.cfg.max_update_value();
        let d = self.cfg.d;
        Diagnostics {
            registers: regs.len(),
            zero_registers: regs.iter().filter(|&&r| r == 0).count(),
            saturated_registers: regs.iter().filter(|&&r| (r >> d) == max_u).count(),
            sparse: self.is_sparse(),
            resident_bytes: match &self.repr {
                Repr::Sparse(s) => s.len() * 4,
                Repr::Dense(r) => r.len() * 8,
            },
            serialized_bytes: match &self.repr {
                Repr::Sparse(s) => s.len() * 4,
                Repr::Dense(_) => self.cfg.packed_len(),
            },
        }
    }

    /// Maximum-likelihood distinct-count estimate with optional first-order
    /// bias correction (eq. 2), and the theoretical RSE as uncertainty.
    pub fn estimate_ml(&self, bias_correction: bool) -> Estimate {
        let coeffs = match &self.repr {
            Repr::Dense(regs) => MlCoefficients::from_registers(&self.cfg, regs),
            Repr::Sparse(_) => {
                let touched = self.sparse_registers();
                MlCoefficients::from_nonzero(
                    &self.cfg,
                    touched.values().copied(),
                    self.cfg.register_count(),
                )
            }
        };
        estimate::ml_estimate(&self.cfg, &coeffs, bias_correction)
    }
}

/// Register-occupancy diagnostics.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Diagnostics {
    /// Number of registers.
    pub registers: usize,
    /// Registers still in the initial state.
    pub zero_registers: usize,
    /// Registers holding the largest representable update value.
    pub saturated_registers: usize,
    /// Whether the sketch is sparse.
    pub sparse: bool,
    /// Resident memory of the register/token storage in bytes.
    pub resident_bytes: usize,
    /// Serialized size in bytes.
    pub serialized_bytes: usize,
}

/// Algorithm 2: register index and new register value after inserting `hash`.
#[inline]
pub(crate) fn updated_register(cfg: &ExaLogLogConfig, regs: &[u64], hash: u64) -> (usize, u64) {
    let (t, d, p) = (u32::from(cfg.t), u32::from(cfg.d), u32::from(cfg.p));
    let idx = ((hash >> t) & ((1u64 << p) - 1)) as usize;
    let masked = hash | ((1u64 << (p + t)) - 1);
    let k = (u64::from(masked.leading_zeros()) << t) + (hash & ((1u64 << t) - 1)) + 1;
    let r = regs[idx];
    let u = r >> d;
    let new = if k > u {
        let delta = k - u;
        let hist = if delta <= u64::from(d) {
            ((1u64 << d) | (r & ((1u64 << d) - 1))) >> delta
        } else {
            0
        };
        (k << d) | hist
    } else if k < u && u - k <= u64::from(d) {
        r | (1u64 << (u64::from(d) - (u - k)))
    } else {
        r
    };
    (idx, new)
}

#[inline]
fn update_register(cfg: &ExaLogLogConfig, regs: &mut [u64], hash: u64) {
    let (idx, new) = updated_register(cfg, regs, hash);
    regs[idx] = new;
}

/// Algorithm 5: merge two registers with equal parameters.
#[inline]
pub(crate) fn merge_register(r1: u64, r2: u64, d: u32) -> u64 {
    let u1 = r1 >> d;
    let u2 = r2 >> d;
    let low = (1u64 << d) - 1;
    if u1 > u2 && u2 > 0 {
        r1 | shr((1u64 << d) | (r2 & low), u1 - u2)
    } else if u2 > u1 && u1 > 0 {
        r2 | shr((1u64 << d) | (r1 & low), u2 - u1)
    } else {
        r1 | r2
    }
}

#[inline]
fn shr(x: u64, s: u64) -> u64 {
    if s >= 64 { 0 } else { x >> s }
}

/// Algorithm 6: reduce registers from `from` to `to` parameters.
fn reduce_registers(from: &ExaLogLogConfig, regs: &[u64], to: &ExaLogLogConfig) -> Vec<u64> {
    let t = u32::from(from.t);
    let (d, d2) = (u64::from(from.d), u64::from(to.d));
    let (p, p2) = (u64::from(from.p), u64::from(to.p));
    let m2 = to.register_count();
    let threshold = ((64 - u64::from(from.t) - p) << t) + 1;
    let mut out = vec![0u64; m2];
    for (i, slot) in out.iter_mut().enumerate() {
        let mut acc = 0u64;
        for j in 0..(1usize << (p - p2)) {
            let mut r = regs[i + j * m2] >> (d - d2);
            let u = r >> d2;
            if u >= threshold {
                let bits_j = 64 - u64::from((j as u64).leading_zeros());
                let shift = ((p - p2) as i64 - bits_j as i64) << t;
                if shift > 0 {
                    let shift = shift as u64;
                    let num_bits = d2 as i64 + threshold as i64 - u as i64;
                    if num_bits > 0 {
                        let nb = num_bits as u64;
                        let high = if nb >= 64 { 0 } else { (r >> nb) << nb };
                        let lowpart = if nb >= 64 { r } else { r & ((1u64 << nb) - 1) };
                        r = high + shr(lowpart, shift);
                    }
                    r += shift << d2;
                }
            }
            acc = merge_register(r, acc, to.d.into());
        }
        *slot = acc;
    }
    out
}

/// Check structural validity of a register value.
fn validate_register(cfg: &ExaLogLogConfig, r: u64) -> Result<(), String> {
    let w = cfg.register_width();
    if w < 64 && r >> w != 0 {
        return Err(format!("value {r:#x} exceeds {w} bits"));
    }
    let d = u64::from(cfg.d);
    let u = r >> d;
    if u > cfg.max_update_value() {
        return Err(format!(
            "update value {u} exceeds maximum {}",
            cfg.max_update_value()
        ));
    }
    // Algorithm 2 sets the history bit of the implicit value 0 (position
    // d - u) on the first insertion, and no bit below it can ever be set.
    if u == 0 {
        if r != 0 {
            return Err("nonzero history with zero update value".into());
        }
    } else if u <= d {
        let pos = d - u;
        if (r >> pos) & 1 != 1 {
            return Err(format!("missing history bit for value 0 (u = {u})"));
        }
        if r & ((1u64 << pos) - 1) != 0 {
            return Err(format!("history bit set below value 0 (u = {u})"));
        }
    }
    Ok(())
}

impl Sketch for ExaLogLog {
    fn algorithm(&self) -> &'static str {
        "exaloglog"
    }
}

impl InsertHash for ExaLogLog {
    fn insert_hash(&mut self, hash: u64) {
        self.add(hash);
    }
}

impl Cardinality for ExaLogLog {
    fn estimate_cardinality(&self) -> Estimate {
        self.estimate_ml(true)
    }
}

impl Mergeable for ExaLogLog {
    /// Merge; sketches must share `t`. Differing `d`/`p` are reduced to the
    /// minimum of both first (paper section 4.1).
    fn merge(&mut self, other: &Self) -> Result<(), SketchError> {
        if self.cfg.t != other.cfg.t {
            return Err(SketchError::Incompatible(format!(
                "t differs: {} vs {}",
                self.cfg.t, other.cfg.t
            )));
        }
        let d = self.cfg.d.min(other.cfg.d);
        let p = self.cfg.p.min(other.cfg.p);
        let target = ExaLogLogConfig::new(self.cfg.t, d, p)?;
        // Sparse + sparse at equal configuration: union of token sets.
        if let (Repr::Sparse(a), Repr::Sparse(b)) = (&mut self.repr, &other.repr)
            && self.cfg == other.cfg
        {
            a.extend(b.iter().copied());
            self.maybe_densify();
            return Ok(());
        }
        let mine = if self.cfg == target {
            self.registers()
        } else {
            self.reduce(d, p)?.registers()
        };
        let theirs = if other.cfg == target {
            other.registers()
        } else {
            other.reduce(d, p)?.registers()
        };
        let merged = mine
            .iter()
            .zip(&theirs)
            .map(|(&a, &b)| merge_register(a, b, d.into()))
            .collect();
        self.cfg = target;
        self.repr = Repr::Dense(merged);
        Ok(())
    }
}
