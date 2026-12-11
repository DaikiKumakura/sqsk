"""Random reference FASTA matching the @SQ lines of a SAM file (CRAM fixture).

Usage: gen_alignment_reference.py input.sam > ref.fa
Reads need not match it: CRAM stores their differences from the reference.
"""
import random
import sys

r = random.Random(36)
for line in open(sys.argv[1]):
    if not line.startswith("@"):
        break
    if line.startswith("@SQ"):
        f = dict(x.split(":", 1) for x in line.rstrip("\n").split("\t")[1:])
        seq = "".join(r.choice("ACGT") for _ in range(int(f["LN"])))
        print(f">{f['SN']}")
        for i in range(0, len(seq), 60):
            print(seq[i:i + 60])
