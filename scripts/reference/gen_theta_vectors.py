"""Generate Theta sketch parity fixtures with Apache DataSketches (Python).

Items are 64-bit integers; DataSketches hashes them as MurmurHash3_x64_128 of
the 8 little-endian bytes with seed 9001 and keeps h1 >> 1. The Rust test
recomputes the same hashes. Run: python scripts/reference/gen_theta_vectors.py
"""
import importlib.metadata
import json
import os

import datasketches as ds

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, "..", "..", "tests", "reference-parity", "theta", "vectors.json")


def build(lg_k, start, n):
    s = ds.update_theta_sketch(lg_k)
    for i in range(start, start + n):
        s.update(i)
    return s


def entries(s):
    return sorted(s.compact(True) if hasattr(s, "compact") else s)


cases = []
for lg_k in (5, 6, 8, 10):
    for n in (0, 1, 10, 31, 100, 1000, 20000):
        s = build(lg_k, 7 * n, n)
        cases.append({"lg_k": lg_k, "start": 7 * n, "n": n, "theta": s.theta64,
                      "estimate": s.get_estimate(), "entries": entries(s)})

setops = []
for lg_k, (sa, na), (sb, nb) in [(8, (0, 5000), (2500, 5000)), (10, (0, 3000), (0, 600)),
                                 (5, (100, 200), (150, 50)), (8, (0, 100000), (90000, 20000))]:
    a, b = build(lg_k, sa, na), build(lg_k, sb, nb)
    for ulg in (lg_k, max(5, lg_k - 2)):
        u = ds.theta_union(ulg)
        u.update(a)
        u.update(b)
        r = u.get_result()
        setops.append({"op": "union", "lg_k": lg_k, "union_lg_k": ulg, "a": [sa, na], "b": [sb, nb],
                       "theta": r.theta64, "estimate": r.get_estimate(), "entries": entries(r)})
    i = ds.theta_intersection()
    i.update(a)
    i.update(b)
    r = i.get_result()
    setops.append({"op": "intersection", "lg_k": lg_k, "a": [sa, na], "b": [sb, nb],
                   "theta": r.theta64, "estimate": r.get_estimate(), "entries": entries(r)})
    r = ds.theta_a_not_b().compute(a, b)
    setops.append({"op": "a_not_b", "lg_k": lg_k, "a": [sa, na], "b": [sb, nb],
                   "theta": r.theta64, "estimate": r.get_estimate(), "entries": entries(r)})

doc = {"provenance": {"reference": "datasketches (Apache DataSketches Python)",
                      "version": importlib.metadata.version("datasketches"),
                      "generator": "scripts/reference/gen_theta_vectors.py",
                      "hash": "murmur3_x64_128(i64 LE, seed 9001).h1 >> 1"},
       "cases": cases, "setops": setops}
with open(out, "w", newline="\n") as f:
    json.dump(doc, f)
print("wrote", len(cases), "cases,", len(setops), "set operations")
