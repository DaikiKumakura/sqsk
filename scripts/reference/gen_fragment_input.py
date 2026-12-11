"""Paired-end SAM input for the fragment parity fixture (ADR-0028).

Name-grouped pairs on chr1: FR proper pairs with soft/hard clips, duplicate
fragments (equal unclipped 5' ends, different names, sometimes different
clipping), FF/RF pairs, pairs with an unmapped mate, unpaired reads, and
secondary/supplementary records. The aligner's proper-pair flag (0x2) is set on FR pairs; mate fields and
MC tags are filled by samtools fixmate (which keeps 0x2 only for FR pairs).
"""
import random

r = random.Random(37)
L = 20000
print("@HD\tVN:1.6\tSO:queryname")
print(f"@SQ\tSN:chr1\tLN:{L}")
print("@RG\tID:rg1\tSM:s1\tLB:lib1")


def seq(n):
    return "".join(r.choice("ACGT") for _ in range(n))


def q(n):
    return "I" * n


def cig(n, lead, trail, hard=False):
    c = "H" if hard else "S"
    mid = n - (0 if hard else lead + trail)
    return (f"{lead}{c}" if lead else "") + f"{mid}M" + (f"{trail}{c}" if trail else "")


def line(name, flag, pos, cigar, n):
    rn, p = ("*", 0) if flag & 4 else ("chr1", pos)
    print("\t".join([name, str(flag), rn, str(p), "0" if flag & 4 else "60", "*" if flag & 4 else cigar,
                     "*", "0", "0", seq(n), q(n), "RG:Z:rg1"]))


frags = []
for i in range(250):
    n = r.choice([75, 100, 150])
    a5 = r.randrange(100, L - 1000)  # unclipped 5' of the forward mate
    b5 = a5 + r.randrange(200, 600)  # unclipped 5' (rightmost) of the reverse mate
    frags.append((n, a5, b5))
    if r.random() < 0.25:  # duplicate of this fragment
        frags.append((n, a5, b5))
k = 0
for n, a5, b5 in frags:
    k += 1
    name = f"p{k:04d}"
    la, ta = (r.randrange(1, 10), 0) if r.random() < 0.3 else (0, 0)
    hard = r.random() < 0.2
    lb, tb = (0, r.randrange(1, 10)) if r.random() < 0.3 else (0, 0)
    # forward mate: aligned start = unclipped 5' + leading clip
    ca = cig(n, la, ta, hard)
    # reverse mate: aligned end + trailing clip = b5
    alen_b = n - (0 if hard else lb + tb)
    cb = cig(n, lb, tb, hard)
    pos_b = b5 - tb - alen_b + 1
    kind = r.random()
    if kind < 0.8:  # FR proper pair (READ1 forward or reverse)
        if r.random() < 0.5:
            line(name, 0x1 | 0x2 | 0x40, a5 + la, ca, n)
            line(name, 0x1 | 0x2 | 0x80 | 0x10, pos_b, cb, n)
        else:
            line(name, 0x1 | 0x2 | 0x40 | 0x10, pos_b, cb, n)
            line(name, 0x1 | 0x2 | 0x80, a5 + la, ca, n)
    elif kind < 0.88:  # FF pair: not proper
        line(name, 0x1 | 0x40, a5 + la, ca, n)
        line(name, 0x1 | 0x80, pos_b, cb, n)
    elif kind < 0.95:  # mate unmapped
        line(name, 0x1 | 0x40, a5 + la, ca, n)
        line(name, 0x1 | 0x80 | 0x4, 0, ca, n)
    else:  # unpaired
        line(name, 0, a5 + la, ca, n)
    if r.random() < 0.05:  # secondary alignment of READ1
        line(name, 0x1 | 0x40 | 0x100, a5 + 1000, f"{n}M", n)
