"""Synthetic interval inputs for the bedtools parity fixture (ADR-0025).

Writes a.bed (BED6 with header lines), the same rows as a.gff3 and a.gtf
(1-based closed), and b.bed. Rows overlap, nest, touch end-to-start and
repeat; no row has zero length (bedtools and SQSK differ only in whether
such a row is a merged interval; SQSK's handling is tested separately).
"""
import os
import random
import sys

out = sys.argv[1]
r = random.Random(25)
CONTIGS = ["chr1", "chr2", "chr10", "chrX"]


def rows(n, rng):
    v = []
    for i in range(n):
        c = rng.choice(CONTIGS)
        s = rng.randrange(0, 5000)
        e = s + rng.randrange(1, 300)
        v.append((c, s, e, f"f{i}", rng.choice("+-")))
        if rng.random() < 0.1:  # end-to-start neighbour
            v.append((c, e, e + rng.randrange(1, 50), f"t{i}", "+"))
        if rng.random() < 0.05:  # duplicate on the other strand
            v.append((c, s, e, f"d{i}", "-"))
    rng.shuffle(v)
    return v


a = rows(400, r)
b = rows(300, random.Random(26))
with open(os.path.join(out, "a.bed"), "w", newline="\n") as f:
    f.write("# synthetic intervals\ntrack name=a\n")
    for c, s, e, n, st in a:
        f.write(f"{c}\t{s}\t{e}\t{n}\t0\t{st}\n")
with open(os.path.join(out, "b.bed"), "w", newline="\n") as f:
    for c, s, e, n, st in b:
        f.write(f"{c}\t{s}\t{e}\t{n}\t0\t{st}\n")
with open(os.path.join(out, "a.gff3"), "w", newline="\n") as f:
    f.write("##gff-version 3\n")
    for c, s, e, n, st in a:
        f.write(f"{c}\tsynthetic\tregion\t{s + 1}\t{e}\t.\t{st}\t.\tID={n}\n")
with open(os.path.join(out, "a.gtf"), "w", newline="\n") as f:
    for c, s, e, n, st in a:
        f.write(f'{c}\tsynthetic\texon\t{s + 1}\t{e}\t.\t{st}\t.\tgene_id "{n}"; transcript_id "{n}.1";\n')
