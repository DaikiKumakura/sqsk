//! Wire encodings of sketch payloads (wire version 1). Every field is
//! explicit and little-endian; no in-memory layout is ever serialized.

use sqsk_bottomk::BottomK;
use sqsk_countmin::CountMin;
use sqsk_exact::ExactSmallSet;
use sqsk_exaloglog::{ExaLogLog, ExaLogLogConfig};
use sqsk_fracminhash::FracMinHash;
use sqsk_hllpp::{HyperLogLogPlusPlus, Repr as HllppRepr};
use sqsk_hyperloglog::HyperLogLog;
use sqsk_interval::IntervalUnion;
use sqsk_probminhash::{ProbMinHash, Signature};
use sqsk_setsketch::{Params as SetSketchParams, SetSketch, Variant as SetSketchVariant};
use sqsk_spacesaving::{Counter, SpaceSaving};
use sqsk_theta::ThetaSketch;
use sqsk_types::SketchError;
use sqsk_ultraloglog::UltraLogLog;

/// Current payload wire version.
pub const WIRE_VERSION: u16 = 1;

fn bad(m: impl Into<String>) -> SketchError {
    SketchError::InvalidState(m.into())
}

struct Cursor<'a> {
    b: &'a [u8],
    i: usize,
}

impl<'a> Cursor<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8], SketchError> {
        let end = self
            .i
            .checked_add(n)
            .filter(|&e| e <= self.b.len())
            .ok_or_else(|| bad("payload truncated"))?;
        let s = &self.b[self.i..end];
        self.i = end;
        Ok(s)
    }
    fn u8(&mut self) -> Result<u8, SketchError> {
        Ok(self.take(1)?[0])
    }
    fn u16(&mut self) -> Result<u16, SketchError> {
        Ok(u16::from_le_bytes(self.take(2)?.try_into().expect("2")))
    }
    fn u32(&mut self) -> Result<u32, SketchError> {
        Ok(u32::from_le_bytes(self.take(4)?.try_into().expect("4")))
    }
    fn u64(&mut self) -> Result<u64, SketchError> {
        Ok(u64::from_le_bytes(self.take(8)?.try_into().expect("8")))
    }
    fn finish(&self) -> Result<(), SketchError> {
        if self.i == self.b.len() {
            Ok(())
        } else {
            Err(bad("trailing bytes in payload"))
        }
    }
    fn version(&mut self) -> Result<(), SketchError> {
        let v = self.u16()?;
        if v == WIRE_VERSION {
            Ok(())
        } else {
            Err(bad(format!("unsupported payload wire version {v}")))
        }
    }
}

/// ExaLogLog: `u16 wire | u8 t | u8 d | u8 p | u8 repr (0 dense packed, 1 sparse) |`
/// dense: packed registers; sparse: `u32 n | n x u32 tokens (strictly increasing)`.
pub fn encode_exaloglog(s: &ExaLogLog) -> Vec<u8> {
    let c = s.config();
    let mut out = WIRE_VERSION.to_le_bytes().to_vec();
    out.extend_from_slice(&[c.t(), c.d(), c.p()]);
    match s.tokens() {
        Some(tokens) => {
            out.push(1);
            out.extend_from_slice(&(tokens.len() as u32).to_le_bytes());
            for t in tokens {
                out.extend_from_slice(&t.to_le_bytes());
            }
        }
        None => {
            out.push(0);
            out.extend_from_slice(&s.to_packed_bytes());
        }
    }
    out
}

/// Decode [`encode_exaloglog`].
pub fn decode_exaloglog(b: &[u8]) -> Result<ExaLogLog, SketchError> {
    let mut c = Cursor { b, i: 0 };
    c.version()?;
    let cfg = ExaLogLogConfig::new(c.u8()?, c.u8()?, c.u8()?)?;
    let s = match c.u8()? {
        0 => ExaLogLog::from_packed_bytes(cfg, c.take(cfg.packed_len())?)?,
        1 => {
            let n = c.u32()? as usize;
            if n.checked_mul(4).is_none_or(|len| len > b.len()) {
                return Err(bad("token count exceeds payload"));
            }
            let tokens = (0..n).map(|_| c.u32()).collect::<Result<Vec<_>, _>>()?;
            if tokens.windows(2).any(|w| w[0] >= w[1]) {
                return Err(bad("tokens not strictly increasing"));
            }
            if !ExaLogLog::is_sparse_size(&cfg, tokens.len()) {
                return Err(bad(
                    "sparse representation above the dense break-even (non-canonical)",
                ));
            }
            ExaLogLog::from_tokens(cfg, &tokens)?
        }
        r => return Err(bad(format!("unknown ExaLogLog representation {r}"))),
    };
    c.finish()?;
    Ok(s)
}

/// HyperLogLog: `u16 wire | u8 p | 6-bit packed registers`.
pub fn encode_hyperloglog(s: &HyperLogLog) -> Vec<u8> {
    let mut out = WIRE_VERSION.to_le_bytes().to_vec();
    out.push(s.p());
    out.extend_from_slice(&s.to_packed_bytes());
    out
}

/// Decode [`encode_hyperloglog`].
pub fn decode_hyperloglog(b: &[u8]) -> Result<HyperLogLog, SketchError> {
    let mut c = Cursor { b, i: 0 };
    c.version()?;
    let p = c.u8()?;
    if !(sqsk_hyperloglog::MIN_P..=sqsk_hyperloglog::MAX_P).contains(&p) {
        return Err(bad(format!("HyperLogLog precision {p} out of range")));
    }
    let s = HyperLogLog::from_packed_bytes(p, c.take(((1usize << p) * 6).div_ceil(8))?)?;
    c.finish()?;
    Ok(s)
}

/// UltraLogLog: `u16 wire | u8 p | 2^p one-byte registers` (hash4j state layout).
pub fn encode_ultraloglog(s: &UltraLogLog) -> Vec<u8> {
    let mut out = WIRE_VERSION.to_le_bytes().to_vec();
    out.push(s.p());
    out.extend_from_slice(s.registers());
    out
}

/// Decode [`encode_ultraloglog`].
pub fn decode_ultraloglog(b: &[u8]) -> Result<UltraLogLog, SketchError> {
    let mut c = Cursor { b, i: 0 };
    c.version()?;
    let p = c.u8()?;
    if !(sqsk_ultraloglog::MIN_P..=sqsk_ultraloglog::MAX_P).contains(&p) {
        return Err(bad(format!("UltraLogLog precision {p} out of range")));
    }
    let s = UltraLogLog::from_registers(p, c.take(1usize << p)?)?;
    c.finish()?;
    Ok(s)
}

/// FracMinHash: `u16 wire | u8 flags (bit 0 abundance) | u64 scaled | u64 n |
/// n x u64 hashes (strictly increasing) | [n x u64 abundances]`.
pub fn encode_fracminhash(s: &FracMinHash) -> Vec<u8> {
    let mut out = WIRE_VERSION.to_le_bytes().to_vec();
    out.push(u8::from(s.track_abundance()));
    out.extend_from_slice(&s.scaled().to_le_bytes());
    out.extend_from_slice(&(s.len() as u64).to_le_bytes());
    for h in s.hashes() {
        out.extend_from_slice(&h.to_le_bytes());
    }
    if s.track_abundance() {
        for (_, a) in s.hashes_with_abundance() {
            out.extend_from_slice(&a.to_le_bytes());
        }
    }
    out
}

/// Decode [`encode_fracminhash`].
pub fn decode_fracminhash(b: &[u8]) -> Result<FracMinHash, SketchError> {
    let mut c = Cursor { b, i: 0 };
    c.version()?;
    let flags = c.u8()?;
    if flags > 1 {
        return Err(bad(format!("unknown FracMinHash flags {flags}")));
    }
    let scaled = c.u64()?;
    let n = c.u64()?;
    let per = if flags == 1 { 16 } else { 8 };
    if n > (b.len() as u64) / per {
        return Err(bad("FracMinHash count exceeds payload"));
    }
    let n = n as usize;
    let hashes: Vec<u64> = (0..n).map(|_| c.u64()).collect::<Result<_, _>>()?;
    let ab: Option<Vec<u64>> = if flags == 1 {
        Some((0..n).map(|_| c.u64()).collect::<Result<_, _>>()?)
    } else {
        None
    };
    c.finish()?;
    FracMinHash::from_parts(scaled, &hashes, ab.as_deref())
}

/// Theta: `u16 wire | u8 lg_k | u64 theta | u64 n | n x u64 values (strictly increasing, 1..theta)`.
pub fn encode_theta(s: &ThetaSketch) -> Vec<u8> {
    let mut out = WIRE_VERSION.to_le_bytes().to_vec();
    out.push(s.lg_k());
    out.extend_from_slice(&s.theta().to_le_bytes());
    out.extend_from_slice(&(s.num_retained() as u64).to_le_bytes());
    for v in s.entries() {
        out.extend_from_slice(&v.to_le_bytes());
    }
    out
}

/// Decode [`encode_theta`].
pub fn decode_theta(b: &[u8]) -> Result<ThetaSketch, SketchError> {
    let mut c = Cursor { b, i: 0 };
    c.version()?;
    let lg_k = c.u8()?;
    let theta = c.u64()?;
    let n = c.u64()?;
    if n > (b.len() as u64) / 8 {
        return Err(bad("Theta count exceeds payload"));
    }
    let v: Vec<u64> = (0..n).map(|_| c.u64()).collect::<Result<_, _>>()?;
    c.finish()?;
    ThetaSketch::from_parts(lg_k, theta, &v)
}

/// HyperLogLog++: `u16 wire | u8 p | u8 sp | u8 representation` then either
/// (0, sparse) `u32 n | n x u32 data (sorted) | u32 m | m x u32 buffer (sorted)`
/// or (1, normal) `2^p` one-byte registers.
pub fn encode_hllpp(s: &HyperLogLogPlusPlus) -> Vec<u8> {
    let mut out = WIRE_VERSION.to_le_bytes().to_vec();
    out.extend_from_slice(&[s.p(), s.sp()]);
    match s.repr() {
        HllppRepr::Sparse { data, buffer } => {
            out.push(0);
            for list in [data.to_vec(), buffer.iter().copied().collect()] {
                out.extend_from_slice(&(list.len() as u32).to_le_bytes());
                for v in list {
                    out.extend_from_slice(&v.to_le_bytes());
                }
            }
        }
        HllppRepr::Normal(regs) => {
            out.push(1);
            out.extend_from_slice(regs);
        }
    }
    out
}

/// Decode [`encode_hllpp`].
pub fn decode_hllpp(b: &[u8]) -> Result<HyperLogLogPlusPlus, SketchError> {
    let mut c = Cursor { b, i: 0 };
    c.version()?;
    let p = c.u8()?;
    let sp = c.u8()?;
    if !(sqsk_hllpp::MIN_P..=sqsk_hllpp::MAX_P).contains(&p)
        || !(p..=sqsk_hllpp::MAX_SP).contains(&sp)
    {
        return Err(bad(format!(
            "HyperLogLog++ precisions p={p} sp={sp} out of range"
        )));
    }
    let repr = match c.u8()? {
        0 => {
            let mut lists = Vec::new();
            for _ in 0..2 {
                let n = c.u32()? as usize;
                if n > b.len() / 4 {
                    return Err(bad("HyperLogLog++ count exceeds payload"));
                }
                lists.push((0..n).map(|_| c.u32()).collect::<Result<Vec<u32>, _>>()?);
            }
            let buffer = lists.pop().expect("two lists");
            if buffer.windows(2).any(|w| w[0] >= w[1]) {
                return Err(bad("HyperLogLog++ buffer not strictly increasing"));
            }
            HllppRepr::Sparse {
                data: lists.pop().expect("two lists"),
                buffer: buffer.into_iter().collect(),
            }
        }
        1 => HllppRepr::Normal(c.take(1usize << p)?.to_vec()),
        r => return Err(bad(format!("unknown HyperLogLog++ representation {r}"))),
    };
    c.finish()?;
    HyperLogLogPlusPlus::from_parts(p, sp, repr)
}

/// Bottom-k: `u16 wire | u8 flags (bit 0 abundance) | u32 k | u64 n (<= k) |
/// n x u64 hashes (strictly increasing) | [n x u64 abundances]`.
pub fn encode_bottomk(s: &BottomK) -> Vec<u8> {
    let mut out = WIRE_VERSION.to_le_bytes().to_vec();
    out.push(u8::from(s.track_abundance()));
    out.extend_from_slice(&(s.k() as u32).to_le_bytes());
    out.extend_from_slice(&(s.len() as u64).to_le_bytes());
    for h in s.hashes() {
        out.extend_from_slice(&h.to_le_bytes());
    }
    if s.track_abundance() {
        for (_, a) in s.hashes_with_abundance() {
            out.extend_from_slice(&a.to_le_bytes());
        }
    }
    out
}

/// Decode [`encode_bottomk`].
pub fn decode_bottomk(b: &[u8]) -> Result<BottomK, SketchError> {
    let mut c = Cursor { b, i: 0 };
    c.version()?;
    let flags = c.u8()?;
    if flags > 1 {
        return Err(bad(format!("unknown bottom-k flags {flags}")));
    }
    let k = c.u32()? as usize;
    let n = c.u64()?;
    if n > (b.len() as u64) / 8 {
        return Err(bad("bottom-k count exceeds payload"));
    }
    let n = n as usize;
    let hashes: Vec<u64> = (0..n).map(|_| c.u64()).collect::<Result<_, _>>()?;
    let ab: Option<Vec<u64>> = if flags == 1 {
        Some((0..n).map(|_| c.u64()).collect::<Result<_, _>>()?)
    } else {
        None
    };
    c.finish()?;
    BottomK::from_parts(k, &hashes, ab.as_deref())
}

/// SetSketch (block 0x0203 or 0x0204 gives the variant): `u16 wire | u32 m |
/// f64 b | f64 a | u16 q | m x u16 registers (each <= q + 1)`.
pub fn encode_setsketch(s: &SetSketch) -> Vec<u8> {
    let p = s.params();
    let mut out = WIRE_VERSION.to_le_bytes().to_vec();
    out.extend_from_slice(&p.m.to_le_bytes());
    out.extend_from_slice(&p.b.to_le_bytes());
    out.extend_from_slice(&p.a.to_le_bytes());
    out.extend_from_slice(&p.q.to_le_bytes());
    for r in s.registers() {
        out.extend_from_slice(&r.to_le_bytes());
    }
    out
}

/// Decode [`encode_setsketch`].
pub fn decode_setsketch(b: &[u8], variant: SetSketchVariant) -> Result<SetSketch, SketchError> {
    let mut c = Cursor { b, i: 0 };
    c.version()?;
    let m = c.u32()?;
    let pb = f64::from_bits(c.u64()?);
    let pa = f64::from_bits(c.u64()?);
    let q = c.u16()?;
    if u64::from(m) * 2 > b.len() as u64 {
        return Err(bad("SetSketch register count exceeds payload"));
    }
    let regs: Vec<u16> = (0..m).map(|_| c.u16()).collect::<Result<_, _>>()?;
    c.finish()?;
    SetSketch::from_registers(variant, SetSketchParams { m, b: pb, a: pa, q }, &regs)
}

/// ProbMinHash: `u16 wire | u32 m | u64 distinct | u64 total weight |
/// m x u64 element hashes` (all zero when empty).
pub fn encode_probminhash(s: &ProbMinHash) -> Vec<u8> {
    let sig = s.signature();
    let mut out = WIRE_VERSION.to_le_bytes().to_vec();
    out.extend_from_slice(&s.m().to_le_bytes());
    out.extend_from_slice(&sig.distinct.to_le_bytes());
    out.extend_from_slice(&sig.total_weight.to_le_bytes());
    for c in sig.components {
        out.extend_from_slice(&c.to_le_bytes());
    }
    out
}

/// Decode [`encode_probminhash`].
pub fn decode_probminhash(b: &[u8]) -> Result<ProbMinHash, SketchError> {
    let mut c = Cursor { b, i: 0 };
    c.version()?;
    let m = c.u32()?;
    let distinct = c.u64()?;
    let total_weight = c.u64()?;
    if m as usize > b.len() / 8 {
        return Err(bad("ProbMinHash component count exceeds payload"));
    }
    let components = (0..m).map(|_| c.u64()).collect::<Result<Vec<_>, _>>()?;
    c.finish()?;
    ProbMinHash::from_signature(
        m,
        Signature {
            distinct,
            total_weight,
            components,
        },
    )
}

/// SpaceSaving: `u16 wire | u32 capacity | u64 total | u32 n | n x (u64 item,
/// u64 count, u64 error)` in internal order (ascending count, then arrival).
pub fn encode_spacesaving(s: &SpaceSaving) -> Vec<u8> {
    let mut out = WIRE_VERSION.to_le_bytes().to_vec();
    out.extend_from_slice(&s.capacity().to_le_bytes());
    out.extend_from_slice(&s.total_weight().to_le_bytes());
    let cs = s.internal_order();
    out.extend_from_slice(&(cs.len() as u32).to_le_bytes());
    for c in cs {
        for v in [c.item, c.count, c.error] {
            out.extend_from_slice(&v.to_le_bytes());
        }
    }
    out
}

/// Decode [`encode_spacesaving`].
pub fn decode_spacesaving(b: &[u8]) -> Result<SpaceSaving, SketchError> {
    let mut c = Cursor { b, i: 0 };
    c.version()?;
    let capacity = c.u32()?;
    let total = c.u64()?;
    let n = c.u32()? as usize;
    if n > b.len() / 24 {
        return Err(bad("SpaceSaving counter count exceeds payload"));
    }
    let mut cs = Vec::with_capacity(n);
    for _ in 0..n {
        cs.push(Counter {
            item: c.u64()?,
            count: c.u64()?,
            error: c.u64()?,
        });
    }
    c.finish()?;
    SpaceSaving::from_parts(capacity, total, &cs)
}

/// Count-Min: `u16 wire | u8 hashes | u32 buckets | u64 seed | u64 total |
/// hashes x buckets x u64 counters (row-major; every row sums to total)`.
pub fn encode_countmin(s: &CountMin) -> Vec<u8> {
    let mut out = WIRE_VERSION.to_le_bytes().to_vec();
    out.push(s.hashes());
    out.extend_from_slice(&s.buckets().to_le_bytes());
    out.extend_from_slice(&s.seed().to_le_bytes());
    out.extend_from_slice(&s.total_weight().to_le_bytes());
    for c in s.counts() {
        out.extend_from_slice(&c.to_le_bytes());
    }
    out
}

/// Decode [`encode_countmin`].
pub fn decode_countmin(b: &[u8]) -> Result<CountMin, SketchError> {
    let mut c = Cursor { b, i: 0 };
    c.version()?;
    let hashes = c.u8()?;
    let buckets = c.u32()?;
    let seed = c.u64()?;
    let total = c.u64()?;
    let n = u64::from(hashes) * u64::from(buckets);
    if n > (b.len() as u64) / 8 {
        return Err(bad("Count-Min counter count exceeds payload"));
    }
    let counts: Vec<u64> = (0..n).map(|_| c.u64()).collect::<Result<_, _>>()?;
    c.finish()?;
    CountMin::from_parts(hashes, buckets, seed, &counts, total)
}

/// Exact small set: `u16 wire | u8 flags (bit 0 overflowed) | u32 capacity | u64 n | n x u64 (strictly increasing)`.
pub fn encode_exact_set(s: &ExactSmallSet) -> Vec<u8> {
    let mut out = WIRE_VERSION.to_le_bytes().to_vec();
    out.push(u8::from(s.overflowed()));
    out.extend_from_slice(&s.capacity().to_le_bytes());
    let hs: Vec<u64> = s.hashes().collect();
    out.extend_from_slice(&(hs.len() as u64).to_le_bytes());
    for h in hs {
        out.extend_from_slice(&h.to_le_bytes());
    }
    out
}

/// Interval union: wire version, contig count (u64), then per contig the
/// name length (u32), name bytes, interval count (u64) and `start, end`
/// pairs (u64 each), all canonical (ascending, disjoint, non-adjacent).
pub fn encode_interval_union(s: &IntervalUnion) -> Vec<u8> {
    let mut out = WIRE_VERSION.to_le_bytes().to_vec();
    let parts = s.contigs();
    out.extend_from_slice(&(parts.len() as u64).to_le_bytes());
    for (name, iv) in parts {
        out.extend_from_slice(&(name.len() as u32).to_le_bytes());
        out.extend_from_slice(&name);
        out.extend_from_slice(&(iv.len() as u64).to_le_bytes());
        for (a, b) in iv {
            out.extend_from_slice(&a.to_le_bytes());
            out.extend_from_slice(&b.to_le_bytes());
        }
    }
    out
}

/// Decode [`encode_interval_union`].
pub fn decode_interval_union(b: &[u8]) -> Result<IntervalUnion, SketchError> {
    let mut c = Cursor { b, i: 0 };
    c.version()?;
    let n = c.u64()?;
    if n > b.len() as u64 {
        return Err(bad("contig count exceeds payload"));
    }
    let mut parts = Vec::new();
    for _ in 0..n {
        let len = c.u32()? as usize;
        let name = c.take(len)?.to_vec();
        let m = c.u64()?;
        if m.checked_mul(16).is_none_or(|l| l > b.len() as u64) {
            return Err(bad("interval count exceeds payload"));
        }
        let iv = (0..m)
            .map(|_| Ok((c.u64()?, c.u64()?)))
            .collect::<Result<Vec<_>, SketchError>>()?;
        parts.push((name, iv));
    }
    c.finish()?;
    IntervalUnion::from_parts(parts).map_err(|e| bad(e.0))
}

/// Decode [`encode_exact_set`].
pub fn decode_exact_set(b: &[u8]) -> Result<ExactSmallSet, SketchError> {
    let mut c = Cursor { b, i: 0 };
    c.version()?;
    let flags = c.u8()?;
    if flags > 1 {
        return Err(bad("unknown exact-set flags"));
    }
    let cap = c.u32()?;
    let n = c.u64()?;
    if n.checked_mul(8).is_none_or(|len| len > b.len() as u64) {
        return Err(bad("hash count exceeds payload"));
    }
    let hs = (0..n).map(|_| c.u64()).collect::<Result<Vec<_>, _>>()?;
    c.finish()?;
    ExactSmallSet::from_parts(cap, flags == 1, &hs)
}
