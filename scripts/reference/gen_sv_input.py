"""Synthetic structural-variant VCF for the variant-sv fixture (ADR-0030).

Symbolic DEL/DUP/INV/CNV with END or only SVLEN, INS with SVLEN, repeated
SVs, IMPRECISE and CIPOS/CIEND records, breakend pairs in all four
orientations (both mate records), breakends with inserted bases, single
breakends and plain SNVs. One ALT per SV record.
"""
import random

r = random.Random(30)
print("##fileformat=VCFv4.3")
for c in ("chr1", "chr2"):
    print(f"##contig=<ID={c},length=1000000>")
for line in (
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
    '##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="Length">',
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">',
    '##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Imprecise">',
    '##INFO=<ID=CIPOS,Number=2,Type=Integer,Description="CI pos">',
    '##INFO=<ID=CIEND,Number=2,Type=Integer,Description="CI end">',
    '##INFO=<ID=MATEID,Number=.,Type=String,Description="Mate">',
    '##ALT=<ID=DEL,Description="Deletion">',
    '##ALT=<ID=DUP,Description="Duplication">',
    '##ALT=<ID=INV,Description="Inversion">',
    '##ALT=<ID=INS,Description="Insertion">',
    '##ALT=<ID=CNV,Description="Copy number">',
):
    print(line)
print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
rows = []
for i in range(80):
    c = r.choice(["chr1", "chr2"])
    p = r.randrange(1000, 900000)
    t = r.choice(["DEL", "DUP", "INV", "CNV", "INS"])
    ln = r.randrange(50, 5000)
    v = r.random()
    if t == "INS":
        info = f"SVTYPE=INS;SVLEN={ln}"
    elif v < 0.5:
        info = f"SVTYPE={t};END={p + ln}" + (f";SVLEN={-ln if t == 'DEL' else ln}" if r.random() < 0.5 else "")
    else:
        info = f"SVTYPE={t};SVLEN={-ln if t == 'DEL' else ln}"
    w = r.random()
    if w < 0.1:
        info += ";IMPRECISE"
    elif w < 0.18:
        info += ";CIPOS=-10,10;CIEND=-5,5"
    rows.append((c, p, f"sv{i}", "N", f"<{t}>", info))
    if r.random() < 0.15:  # the same SV called again
        rows.append((c, p, f"sv{i}b", "N", f"<{t}>", info))
# Breakend pairs: (local-left, mate-left) for all four orientations.
for j in range(24):
    a = ("chr1", r.randrange(1000, 900000))
    b = (r.choice(["chr1", "chr2"]), r.randrange(1000, 900000))
    o = j % 4
    fa = {0: "N[{c}:{p}[", 1: "N]{c}:{p}]", 2: "]{c}:{p}]N", 3: "[{c}:{p}[N"}[o]
    # mate record's ALT describing the same junction from the other side
    fb = {0: "]{c}:{p}]N", 1: "N]{c}:{p}]", 2: "N[{c}:{p}[", 3: "[{c}:{p}[N"}[o]
    extra = ";IMPRECISE" if j % 7 == 6 else ""
    rows.append((a[0], a[1], f"bnd{j}a", "N", fa.format(c=b[0], p=b[1]), f"SVTYPE=BND;MATEID=bnd{j}b" + extra))
    rows.append((b[0], b[1], f"bnd{j}b", "N", fb.format(c=a[0], p=a[1]), f"SVTYPE=BND;MATEID=bnd{j}a" + extra))
rows.append(("chr1", 5000, "ins_bnd", "N", "NACGT[chr2:7000[", "SVTYPE=BND"))
rows.append(("chr1", 6000, "single", "N", "N.", "SVTYPE=BND"))
for k in range(10):
    rows.append(("chr2", 100 + k * 10, f"snv{k}", "A", "G", "."))
rows.sort(key=lambda x: (x[0], x[1]))
for row in rows:
    print("\t".join(map(str, [*row[:5], ".", "PASS", row[5]])))
