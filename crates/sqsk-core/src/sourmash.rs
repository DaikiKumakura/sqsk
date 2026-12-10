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
