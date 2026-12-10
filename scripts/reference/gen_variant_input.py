"""Deterministic reference FASTA and VCF for the variant parity fixture.

Usage: gen_variant_input.py OUTDIR. Writes ref.fa and input.vcf covering SNVs,
MNPs, indels inside repeats written right-shifted or with padding,
multiallelic records, records whose REF needs no change, '*' and symbolic
alleles, missing ALT, filtered records and genotypes (phased, unphased,
missing, haploid). Standard library only.
"""
import os
import random
import sys

out = sys.argv[1]
r = random.Random(20261211)
seq = []
while len(seq) < 3000:
    v = r.random()
    if v < 0.1:
        unit = "".join(r.choice("ACGT") for _ in range(r.choice([1, 2, 3])))
        seq.extend(unit * r.randrange(3, 8))
    else:
        seq.append(r.choice("ACGT"))
ref = "".join(seq[:3000])
with open(os.path.join(out, "ref.fa"), "wb") as f:
    f.write(b">chr1 test\n")
    for i in range(0, len(ref), 60):
        f.write(ref[i : i + 60].encode() + b"\n")


def base(p):  # 1-based
    return ref[p - 1]


def other(b):
    return r.choice([x for x in "ACGT" if x != b])


samples = ["s1", "s2", "s3"]
lines = [
    "##fileformat=VCFv4.3",
    "##contig=<ID=chr1,length=%d>" % len(ref),
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FILTER=<ID=q10,Description="Low quality">',
    '##ALT=<ID=DEL,Description="Deletion">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples),
]
recs = []
gts = ["0/0", "0/1", "1/1", "0|1", "1|0", "./.", ".", "1", "0/.", "1/2", "2|2"]


def gt(nalt):
    out = []
    for _ in samples:
        g = r.choice(gts)
        if nalt < 2:
            g = g.replace("2", "1")
        out.append(g)
    return out


p = 20
while p < len(ref) - 40:
    p += r.randrange(15, 40)
    kind = r.random()
    if kind < 0.3:
        refa, alts = base(p), [other(base(p))]
    elif kind < 0.4:
        refa = ref[p - 1 : p + 1]
        alts = [other(refa[0]) + other(refa[1])]
    elif kind < 0.55:  # deletion, possibly in a repeat, with extra right context
        n = r.randrange(1, 4)
        refa = ref[p - 1 : p + n + r.randrange(0, 3)]
        alts = [refa[0] + refa[1 + n :]]
    elif kind < 0.7:  # insertion with extra padding on both sides
        ins = "".join(r.choice("ACGT") for _ in range(r.randrange(1, 4)))
        pad = r.randrange(0, 3)
        refa = ref[p - 1 : p + pad]
        alts = [refa[0] + ins + refa[1:]]
    elif kind < 0.8:  # multiallelic: SNV + deletion
        refa = ref[p - 1 : p + 2]
        alts = [other(refa[0]) + refa[1:], refa[0]]
    elif kind < 0.85:  # duplicate of a repeat unit, written at the right end
        refa = base(p)
        alts = [refa + ref[p - 3 : p]]
    elif kind < 0.88:
        refa, alts = base(p), ["<DEL>"]
    elif kind < 0.91:
        refa = base(p)
        alts = [other(refa), "*"]
    elif kind < 0.93:
        refa, alts = base(p), ["."]
    else:  # REF and ALT sharing a long common suffix (MNP-like)
        refa = ref[p - 1 : p + 3]
        alts = [other(refa[0]) + refa[1:]]
    alts = [a for a in alts if a != refa] or ["."]
    filt = "q10" if r.random() < 0.05 else "PASS"
    nalt = 0 if alts == ["."] else len(alts)
    recs.append("\t".join(["chr1", str(p), ".", refa, ",".join(alts), "50", filt, ".", "GT"] + gt(nalt)))
with open(os.path.join(out, "input.vcf"), "wb") as f:
    f.write(("\n".join(lines + recs) + "\n").encode())
