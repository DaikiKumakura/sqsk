"""Deterministic SAM test input for the alignment parity fixture.

Covers paired/unpaired, forward/reverse, secondary, supplementary
(hard-clipped), unmapped, duplicate and QC-fail records, varied MAPQ, two
read groups and records without RG, N bases and
lower-case bases. Standard library only. Writes SAM to stdout.
"""
import random
import sys

r = random.Random(20261210)
ref = "".join(r.choice("ACGT") for _ in range(6000))
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


def qual(n):
    return "".join(chr(33 + r.randrange(2, 41)) for _ in range(n))


out = ["@HD\tVN:1.6\tSO:unsorted", "@SQ\tSN:chr1\tLN:%d" % len(ref), "@RG\tID:rg1\tSM:s1", "@RG\tID:rg2\tSM:s1"]
# MAPQ and read groups come from a separate generator so the records above
# stay as they were; some records have no RG tag.
r2 = random.Random(29)


def rec(name, flag, pos, cigar, seq, q, extra=""):
    rname = "chr1" if not flag & 4 else "*"
    p = pos if not flag & 4 else 0
    mapq = r2.choice([0, 3, 15, 19, 20, 37, 60, 60, 60, 60]) if not flag & 4 else 0
    rg = r2.choice(["rg1", "rg1", "rg2", None])
    tags = [t for t in (extra, "RG:Z:" + rg if rg else "") if t]
    out.append("\t".join([name, str(flag), rname, str(p), str(mapq), cigar, "*", "0", "0", seq, q] + tags))


for i in range(300):
    n = r.choice([50, 75, 100, 151])
    pos = r.randrange(1, len(ref) - n - 10)
    frag = ref[pos - 1 : pos - 1 + n]
    if r.random() < 0.05:
        frag = frag[:10] + "N" + frag[11:]
    if r.random() < 0.05:
        frag = frag[:20] + frag[20:30].lower() + frag[30:]
    rev = r.random() < 0.5
    paired = r.random() < 0.6
    flag = 0x10 if rev else 0
    if r.random() < 0.05:
        flag |= 0x400
    if r.random() < 0.03:
        flag |= 0x200
    name = "read%04d" % i
    q = qual(n)
    # Primary CIGAR with clips, insertions or deletions (SEQ length equals
    # the query-consuming operations M/I/S).
    cig = "%dM" % n
    v = r.random()
    if v < 0.15:
        c1, c2 = r.randrange(1, 12), r.randrange(0, 12)
        cig = "%dS%dM" % (c1, n - c1) + ("" if c2 == 0 or c2 >= n - c1 else "")
        if c2 and n - c1 - c2 > 5:
            cig = "%dS%dM%dS" % (c1, n - c1 - c2, c2)
    elif v < 0.25:
        a_ = r.randrange(10, n - 10)
        cig = "%dM%dD%dM" % (a_, r.randrange(1, 6), n - a_)
    elif v < 0.33:
        a_, ins = r.randrange(10, n - 15), r.randrange(1, 5)
        cig = "%dM%dI%dM" % (a_, ins, n - a_ - ins)
    elif v < 0.38:
        cig = "3H%dM4S" % (n - 4)
    if paired:
        mate = ref[pos + 50 : pos + 50 + n] if pos + 50 + n <= len(ref) else ref[-n:]
        f1 = flag | 0x1 | 0x40
        f2 = (0x1 | 0x80) | (0 if rev else 0x10)
        rec(name, f1, pos, cig, frag, q)
        rec(name, f2, max(1, min(pos + 51, len(ref) - n)), "%dM" % n, mate if not f2 & 0x10 else mate, qual(n))
    else:
        rec(name, flag, pos, cig, frag, q)
    if r.random() < 0.1:  # secondary alignment, SEQ omitted
        rec(name, (flag & 0x10) | 0x100 | (0x41 if paired else 0), r.randrange(1, len(ref) - n), "%dM" % n, "*", "*")
    if r.random() < 0.08:  # supplementary, hard clipped
        k = n // 2
        rec(name, (flag & 0x10) | 0x800 | (0x41 if paired else 0), r.randrange(1, len(ref) - k), "%dH%dM" % (n - k, k), frag[n - k :], q[n - k :])
for i in range(30):  # unmapped
    n = 80
    s = "".join(r.choice("ACGT") for _ in range(n))
    rec("unmapped%03d" % i, 0x4, 0, "*", s, qual(n))

sys.stdout.buffer.write(("\n".join(out) + "\n").encode("ascii"))
