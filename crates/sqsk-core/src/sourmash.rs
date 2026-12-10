//! Export of FracMinHash sketches as sourmash signature JSON (format 0.4).
//!
//! Only sets built with the `sourmash-dna` profile and the sourmash-compatible
//! hash can be exported: their hash values are identical to sourmash's, so
//! the exported signature is what `sourmash sketch dna` produces for the same
//! k, scaled and input. Nothing is derived from SQSK-native hashes.

use crate::{AnySketch, Error, SketchSet};
use md5::{Digest, Md5};
use serde_json::{Value, json};
use sqsk_fracminhash::FracMinHash;
use sqsk_hash::HashAlgorithm;
use sqsk_profile::Profile;

/// sourmash's signature checksum: MD5 over the decimal k-mer size followed by
/// each retained hash in decimal.
pub fn signature_md5(ksize: usize, mh: &FracMinHash) -> String {
    md5_of(ksize, mh.hashes())
}

fn md5_of(ksize: usize, hashes: impl Iterator<Item = u64>) -> String {
    let mut ctx = Md5::new();
    ctx.update(ksize.to_string());
    for h in hashes {
        ctx.update(h.to_string());
    }
    ctx.finalize().iter().map(|b| format!("{b:02x}")).collect()
}

fn sig_json(
    num: usize,
    ksize: usize,
    seed: u64,
    max_hash: u64,
    hashes: Vec<u64>,
    abund: Option<Vec<u64>>,
) -> Value {
    let mut v = json!({
        "num": num,
        "ksize": ksize,
        "seed": seed,
        "max_hash": max_hash,
        "md5sum": md5_of(ksize, hashes.iter().copied()),
        "mins": hashes,
        "molecule": "DNA",
    });
    if let Some(a) = abund {
        v["abundances"] = json!(a);
    }
    v
}

/// sourmash signature JSON for every FracMinHash sketch of `set`.
pub fn to_signature_json(set: &SketchSet, name: Option<&str>) -> Result<Value, Error> {
    let Profile::SourmashDna { k } = *set.profile() else {
        return Err(Error::Incompatible(
            "sourmash export requires the sourmash-dna profile".into(),
        ));
    };
    if set.hasher().algorithm() != HashAlgorithm::SourmashMurmur64 {
        return Err(Error::Incompatible(
            "sourmash export requires the sourmash_compatible hash".into(),
        ));
    }
    let seed = set.hasher().seed();
    let sigs: Vec<Value> = set
        .sketches()
        .iter()
        .filter_map(|s| match s {
            AnySketch::FracMinHash(mh) => Some(sig_json(
                0,
                k,
                seed,
                mh.max_hash(),
                mh.hashes().collect(),
                mh.track_abundance()
                    .then(|| mh.hashes_with_abundance().map(|(_, a)| a).collect()),
            )),
            AnySketch::BottomK(b) => Some(sig_json(
                b.k(),
                k,
                seed,
                0,
                b.hashes().collect(),
                b.track_abundance()
                    .then(|| b.hashes_with_abundance().map(|(_, a)| a).collect()),
            )),
            _ => None,
        })
        .collect();
    if sigs.is_empty() {
        return Err(Error::Incompatible(
            "no FracMinHash or bottom-k sketch to export".into(),
        ));
    }
    Ok(json!([{
        "class": "sourmash_signature",
        "email": "",
        "hash_function": "0.murmur64",
        "filename": Value::Null,
        "name": name,
        "license": "CC0",
        "signatures": sigs,
        "version": 0.4,
    }]))
}

/// Largest decompressed sourmash signature accepted by
/// [`from_signature_bytes`] (1 GiB, below the 4 GiB container block limit).
pub const MAX_SIGNATURE_LEN: u64 = 1 << 30;

/// Import a sourmash signature file (JSON, optionally gzip or zstd
/// compressed). All records must describe one dataset; its DNA MinHashes
/// with k-mer size `ksize` (or the only k-mer size present) use
/// `0.murmur64`. Scaled MinHashes become FracMinHash sketches and `num`
/// MinHashes become bottom-k sketches. Exact statistics are unknown and are
/// recorded as such. The original record is kept in an optional
/// sourmash-signature block, and its name, filename and license in
/// `extensions.sourmash`.
pub fn from_signature_bytes(raw: &[u8], ksize: Option<usize>) -> Result<SketchSet, Error> {
    use std::io::Read;
    let bad = |m: String| Error::Input(format!("sourmash signature: {m}"));
    let mut input = sqsk_io::from_reader(Box::new(std::io::Cursor::new(raw.to_vec())))
        .map_err(|e| bad(e.to_string()))?;
    // Bound the decompressed size (a compression bomb must not exhaust
    // memory), and keep the stored copy within the container limits.
    let limit = MAX_SIGNATURE_LEN;
    let mut text = Vec::new();
    (&mut input.reader)
        .take(limit + 1)
        .read_to_end(&mut text)
        .map_err(|e| bad(e.to_string()))?;
    if text.len() as u64 > limit {
        return Err(bad(format!("decompressed signature exceeds {limit} bytes")));
    }
    let doc: Value = serde_json::from_slice(&text).map_err(|e| bad(e.to_string()))?;
    let records = doc
        .as_array()
        .ok_or_else(|| bad("expected a JSON array of signatures".into()))?;
    // sourmash 4 writes one record per parameter set; all records must
    // describe the same dataset (same name and filename).
    let rec = records
        .first()
        .ok_or_else(|| bad("no signature record".into()))?;
    let mut sigs: Vec<&Value> = Vec::new();
    for r in records {
        if r["hash_function"].as_str() != Some("0.murmur64") {
            return Err(bad("only the 0.murmur64 hash function is supported".into()));
        }
        if r["name"] != rec["name"] || r["filename"] != rec["filename"] {
            return Err(bad(
                "records describe different datasets; split the file first".into(),
            ));
        }
        sigs.extend(
            r["signatures"]
                .as_array()
                .ok_or_else(|| bad("missing signatures".into()))?,
        );
    }
    let dna: Vec<&Value> = sigs
        .into_iter()
        .filter(|s| {
            s["molecule"]
                .as_str()
                .is_some_and(|m| m.eq_ignore_ascii_case("dna"))
        })
        .collect();
    let mut ks: Vec<u64> = dna.iter().filter_map(|s| s["ksize"].as_u64()).collect();
    ks.sort_unstable();
    ks.dedup();
    let k = match (ksize, ks.as_slice()) {
        (Some(k), _) if ks.contains(&(k as u64)) => k,
        (Some(k), _) => {
            return Err(bad(format!(
                "no DNA MinHash with k = {k} (available: {ks:?})"
            )));
        }
        (None, [k]) => *k as usize,
        (None, []) => {
            return Err(bad(
                "no DNA MinHash (protein, Dayhoff and HP are not supported)".into(),
            ));
        }
        (None, _) => return Err(bad(format!("several k-mer sizes {ks:?}; choose one"))),
    };
    let chosen: Vec<&Value> = dna
        .into_iter()
        .filter(|s| s["ksize"].as_u64() == Some(k as u64))
        .collect();
    let seed = chosen[0]["seed"]
        .as_u64()
        .ok_or_else(|| bad("missing seed".into()))?;
    let mut sketches = Vec::new();
    for s in &chosen {
        if s["seed"].as_u64() != Some(seed) {
            return Err(bad("MinHashes with different seeds".into()));
        }
        let u64s = |v: &Value| -> Result<Vec<u64>, Error> {
            v.as_array()
                .ok_or_else(|| bad("expected an array".into()))?
                .iter()
                .map(|x| {
                    x.as_u64()
                        .ok_or_else(|| bad("expected unsigned integers".into()))
                })
                .collect()
        };
        let mins = u64s(&s["mins"])?;
        let abund = if s["abundances"].is_null() {
            None
        } else {
            Some(u64s(&s["abundances"])?)
        };
        if let Some(md5) = s["md5sum"].as_str()
            && md5_of(k, mins.iter().copied()) != md5
        {
            return Err(bad(
                "md5sum does not match the hashes (corrupted signature)".into(),
            ));
        }
        let num = s["num"].as_u64().unwrap_or(0);
        let max_hash = s["max_hash"].as_u64().unwrap_or(0);
        let sketch = match (num, max_hash) {
            (n, 0) if n > 0 => AnySketch::BottomK(sqsk_bottomk::BottomK::from_parts(
                n as usize,
                &mins,
                abund.as_deref(),
            )?),
            (0, mh) if mh > 0 => {
                let scaled = sqsk_fracminhash::scaled_for_max_hash(mh).ok_or_else(|| {
                    bad(format!(
                        "max_hash {mh} does not correspond to an integer scaled value"
                    ))
                })?;
                AnySketch::FracMinHash(FracMinHash::from_parts(scaled, &mins, abund.as_deref())?)
            }
            _ => {
                return Err(bad(
                    "MinHash must be either scaled (max_hash) or fixed-size (num)".into(),
                ));
            }
        };
        sketches.push(sketch);
    }
    let cfg = crate::BuildConfig {
        profile: Profile::SourmashDna { k },
        sketches: vec![],
        hash: HashAlgorithm::SourmashMurmur64,
        seed,
        record_file_name: false,
        alignment_filter: Default::default(),
        reference: None,
    };
    let mut set = SketchSet::new_empty(&cfg)?;
    set.sketches = sketches;
    set.forget_stats();
    set.extensions = json!({"sourmash": {"name": rec["name"], "filename": rec["filename"], "license": rec["license"]}});
    set.opaque_blocks.push(sqsk_format::Block {
        block_type: sqsk_format::registry::block_type::SOURMASH_SIGNATURE,
        profile_id: 0,
        codec: sqsk_format::registry::Codec::Zstd,
        flags: 0,
        payload: serde_json::to_vec(&doc).expect("serializable"),
    });
    Ok(set)
}
