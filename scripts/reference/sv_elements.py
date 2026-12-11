"""Distinct structural-variant identities from `bcftools query` (ADR-0030).

stdin: CHROM, POS, ALT, INFO/END, INFO/SVLEN, INFO/IMPRECISE, INFO/CIPOS,
INFO/CIEND (tab-separated, '.' when absent). Prints the distinct count of
the identities defined in ADR-0030; only that textual rule is applied here.
"""
import re
import sys

seen = set()
for line in sys.stdin:
    chrom, pos, alt, end, svlen, imp, cipos, ciend = line.rstrip("\n").split("\t")
    pos = int(pos)
    imprecise = imp == "1" or cipos != "." or ciend != "."
    if alt.startswith("<"):
        if imprecise:
            continue
        if alt.startswith("<INS"):
            if svlen == ".":
                continue
            seen.add(("S", chrom, pos, alt, abs(int(svlen))))
        else:
            e = int(end) if end != "." else (pos + abs(int(svlen)) if svlen != "." else None)
            if e is not None:
                seen.add(("S", chrom, pos, alt, e))
        continue
    m = re.fullmatch(r"([A-Za-z]*)([\[\]])(.+):(\d+)\2([A-Za-z]*)", alt)
    if not m:
        continue
    before, br, mc, mp, after = m.groups()
    t = before or after
    if imprecise or len(t) != 1 or (before and after):
        continue
    own_left = bool(before)
    mate_left = br == "]"
    sides = sorted([(chrom, pos, own_left), (mc, int(mp), mate_left)])
    seen.add(("B", *sides[0], *sides[1]))
print(len(seen))
