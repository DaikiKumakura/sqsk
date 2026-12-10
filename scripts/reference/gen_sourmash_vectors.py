"""Generate sourmash FracMinHash parity fixtures (tests/reference-parity/sourmash).

Writes a FASTA file with mixed case, N and U symbols, and the signatures that
sourmash computes for it, both through the Python API (add_sequence with
force=True) and through the `sourmash sketch dna` command line.
Run: python scripts/reference/gen_sourmash_vectors.py
"""
import json, os, random, subprocess, sys, tempfile

import sourmash
from sourmash import MinHash

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, "..", "..", "tests", "reference-parity", "sourmash")
rng = random.Random(20261209)

records = []
for i in range(40):
    n = rng.randint(50, 3000)
    seq = "".join(rng.choice("ACGT") for _ in range(n))
    seq = list(seq)
    for _ in range(rng.randint(0, 4)):  # ambiguity, RNA and case variation
        j = rng.randrange(n)
        seq[j] = rng.choice("NnRUacgt")
    records.append((f"r{i}", "".join(seq)))
fasta = "".join(f">{name} test\n{seq}\n" for name, seq in records)
with open(os.path.join(out, "input.fa"), "w", newline="\n") as f:
    f.write(fasta)

cases = []
for k, scaled, abund in [(21, 1, True), (21, 10, False), (31, 5, True), (15, 100, False)]:
    mh = MinHash(n=0, ksize=k, scaled=scaled, track_abundance=abund)
    for _, seq in records:
        mh.add_sequence(seq, force=True)
    sig = sourmash.SourmashSignature(mh, name="input")
    hashes = dict(mh.hashes)  # mh.hashes builds a new dict on every access
    cases.append({"k": k, "scaled": scaled, "abundance": abund,
                  "max_hash": mh._max_hash, "md5sum": sig.md5sum(),
                  "hashes": sorted(hashes),
                  "abundances": [hashes[h] for h in sorted(hashes)] if abund else None})

num_cases = []
half = len(records) // 2
for k, num, abund in [(21, 50, False), (31, 500, True), (15, 5000, False)]:
    mhs = []
    for part in (records, records[:half], records[half // 2:]):
        mh = MinHash(n=num, ksize=k, track_abundance=abund)
        for _, seq in part:
            mh.add_sequence(seq, force=True)
        mhs.append(mh)
    whole = dict(mhs[0].hashes)
    sig = sourmash.SourmashSignature(mhs[0], name="input")
    num_cases.append({"k": k, "num": num, "abundance": abund, "md5sum": sig.md5sum(),
                      "hashes": sorted(whole),
                      "abundances": [whole[h] for h in sorted(whole)] if abund else None,
                      "jaccard_first_half_vs_middle": mhs[1].jaccard(mhs[2])})

# The sourmash command line must agree with the API for the same parameters.
with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as d:
    sigpath = os.path.join(d, "cli.sig")
    subprocess.run([sys.executable, "-m", "sourmash", "sketch", "dna", "-p", "k=21,scaled=10",
                    os.path.join(out, "input.fa"), "-o", sigpath], check=True, capture_output=True)
    cli = list(sourmash.load_file_as_signatures(sigpath))[0]
    api = next(c for c in cases if c["k"] == 21 and c["scaled"] == 10)
    assert sorted(cli.minhash.hashes) == api["hashes"], "sourmash CLI and API disagree"
    assert cli.md5sum() == api["md5sum"]

# A real multi-k signature file for import tests. sourmash runs in the
# fixture directory with a relative path so no local path is recorded, and the
# JSON is stored uncompressed so that regeneration is byte-reproducible.
subprocess.run([sys.executable, "-m", "sourmash", "sketch", "dna",
                "-p", "k=21,scaled=10,abund", "-p", "k=31,num=500,abund",
                "input.fa", "-o", "input.sig"], check=True, capture_output=True, cwd=out)
with open(os.path.join(out, "input.sig"), "rb") as f:
    assert b"Users" not in f.read()

max_hash = {str(s): MinHash(n=0, ksize=21, scaled=s)._max_hash for s in [1, 2, 3, 7, 10, 100, 1000, 1024, 10000, 123457, 2**32 - 1]
            + random.Random(7).sample(range(2, 2**32), 300)}
doc = {"provenance": {"reference": "sourmash", "version": sourmash.VERSION,
                      "generator": "scripts/reference/gen_sourmash_vectors.py",
                      "note": "API add_sequence(force=True); CLI 'sourmash sketch dna -p k=21,scaled=10' checked equal"},
       "cases": cases, "num_cases": num_cases, "max_hash": max_hash}
with open(os.path.join(out, "vectors.json"), "w", newline="\n") as f:
    json.dump(doc, f)
print("wrote", len(cases), "cases")
