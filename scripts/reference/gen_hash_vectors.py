"""Generate hash parity vectors from external reference implementations.

Run inside the `sqsk` conda environment:
    python scripts/reference/gen_hash_vectors.py > tests/reference-parity/hash/vectors.json
"""
import hashlib
import importlib.metadata
import hmac
import json
import platform

import mmh3
import sourmash
import xxhash
from sourmash.minhash import hash_murmur

INPUTS = [b"", b"a", b"hello", b"ACGT", b"ACGTACGTACGTACGTACGTA",
          b"The quick brown fox jumps over the lazy dog",
          bytes(range(256)), b"x" * 1000]
SEEDS = [0, 1, 42, 0xFFFFFFFF]


def u64(v):
    return v & 0xFFFFFFFFFFFFFFFF


cases = []
for data in INPUTS:
    case = {"input_hex": data.hex()}
    case["murmur3_x64_128"] = []
    for seed in SEEDS:
        h1, h2 = mmh3.hash64(data, seed, x64arch=True, signed=False)
        case["murmur3_x64_128"].append({"seed": seed, "h1": str(h1), "h2": str(h2)})
    case["xxh3_64"] = [{"seed": s, "value": str(xxhash.xxh3_64_intdigest(data, seed=s))} for s in [0, 42, 0xDEADBEEFCAFEBABE]]
    case["xxh3_128"] = [{"seed": s, "value": str(xxhash.xxh3_128_intdigest(data, seed=s))} for s in [0, 42]]
    case["sha256"] = hashlib.sha256(data).hexdigest()
    case["hmac_sha256_key_sqsk"] = hmac.new(b"sqsk-test-key", data, hashlib.sha256).hexdigest()
    cases.append(case)

kmers = ["ACGTACGTACGTACGTACGTA", "TTTTTTTTTTTTTTTTTTTTT", "GATTACAGATTACAGATTACA"]
sourmash_cases = [{"kmer": k, "seed": 42, "hash": str(u64(hash_murmur(k, 42)))} for k in kmers]

print(json.dumps({
    "provenance": {
        "generator": "scripts/reference/gen_hash_vectors.py",
        "python": platform.python_version(),
        "mmh3": importlib.metadata.version("mmh3"),
        "xxhash": xxhash.VERSION,
        "sourmash": sourmash.VERSION,
    },
    "cases": cases,
    "sourmash_hash_murmur": sourmash_cases,
}, indent=1))
