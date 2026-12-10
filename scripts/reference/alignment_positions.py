"""Expected alignment positions from `bedtools bamtobed -cigar` output.

Reads BED6+CIGAR on stdin (0-based half-open aligned span from bedtools) and
writes, per alignment, chrom, leftmost aligned position (1-based), unclipped
5' position (1-based; soft and hard clips added back, as Picard and samtools
markdup do) and strand. Only the clip adjustment is computed here.
"""
import re
import sys

out = []
for line in sys.stdin:
    chrom, start, end, _name, _score, strand, cigar = line.rstrip("\n").split("\t")[:7]
    ops = re.findall(r"(\d+)([MIDNSHP=X])", cigar)
    lead = 0
    for n, o in ops:
        if o not in "SH":
            break
        lead += int(n)
    trail = 0
    for n, o in reversed(ops):
        if o not in "SH":
            break
        trail += int(n)
    left = int(start) + 1
    five = left - lead if strand == "+" else int(end) + trail
    out.append("%s\t%d\t%d\t%s" % (chrom, left, five, strand))
sys.stdout.buffer.write(("\n".join(out) + "\n").encode("ascii"))
