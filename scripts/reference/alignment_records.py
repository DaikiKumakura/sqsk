"""Canonical alignment records from `samtools view -F 0x4` text (ADR-0029).

Reads SAM records on stdin and writes one line per record: name, segment
digit, reference, POS, strand and CIGAR with = and X written as M and
adjacent equal operations joined. Only this textual canonicalisation is
done here; which records are mapped is decided by samtools.
"""
import re
import sys

for line in sys.stdin:
    f = line.rstrip("\n").split("\t")
    flag = int(f[1])
    seg = "1" if flag & 0x1 and flag & 0x40 and not flag & 0x80 else "2" if flag & 0x1 and flag & 0x80 and not flag & 0x40 else "0"
    ops = []
    for n, o in re.findall(r"(\d+)([MIDNSHP=X])", f[5]):
        o = "M" if o in "=X" else o
        n = int(n)
        if n == 0:
            continue
        if ops and ops[-1][1] == o:
            ops[-1][0] += n
        else:
            ops.append([n, o])
    cig = "".join(f"{n}{o}" for n, o in ops)
    print("\t".join([f[0], seg, f[2], f[3], "-" if flag & 0x10 else "+", cig]))
