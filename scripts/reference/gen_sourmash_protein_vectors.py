"""sourmash protein and translated k-mer hashes (tests/reference-parity/sourmash).

protein.fa holds random protein sequences (with lower case, X and '*');
the DNA input is the existing input.fa (lower case, N, IUPAC codes, U).
Writes protein_vectors.json: the complete hash sets (scaled=1) sourmash
computes with add_protein (protein-kmer) and with add_sequence on a
protein MinHash (six-frame translation; translated-kmer).
Run: python scripts/reference/gen_sourmash_protein_vectors.py
"""
import json
import os
import random

import sourmash
from sourmash import MinHash

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, "..", "..", "tests", "reference-parity", "sourmash")
rng = random.Random(32)
aa = "ACDEFGHIKLMNPQRSTVWY"
prots = []
for i in range(30):
    s = list("".join(rng.choice(aa) for _ in range(rng.randint(20, 400))))
    for _ in range(rng.randint(0, 3)):
        j = rng.randrange(len(s))
        s[j] = rng.choice("Xx*acd")
    prots.append(("p%d" % i, "".join(s)))
with open(os.path.join(out, "protein.fa"), "w", newline="\n") as f:
    f.write("".join(">%s\n%s\n" % p for p in prots))
dna = []
name = None
for line in open(os.path.join(out, "input.fa")):
    line = line.strip()
    if line.startswith(">"):
        dna.append("")
    else:
        dna[-1] += line
cases = []
for k in (5, 7, 10):
    m = MinHash(n=0, ksize=k, scaled=1, is_protein=True)
    for _, s in prots:
        m.add_protein(s)
    t = MinHash(n=0, ksize=k, scaled=1, is_protein=True)
    for s in dna:
        t.add_sequence(s, force=True)
    cases.append({"k": k, "protein_hashes": sorted(m.hashes), "translated_hashes": sorted(t.hashes)})
json.dump({"sourmash": sourmash.VERSION, "seed": 42, "cases": cases},
          open(os.path.join(out, "protein_vectors.json"), "w", newline="\n"))
