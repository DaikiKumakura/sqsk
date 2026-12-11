"""VRS 2.0 allele identifiers from vrs-python (reference for ADR-0031).

Usage: vrs_ids.py ref.fa input.vcf > expected_vrs.tsv
For every sequence ALT (as split by bcftools norm -m-any input), writes
CHROM, POS, REF, ALT and the ga4gh:VA identifier of the fully-justified
normalised allele, computed by vrs-python with an in-memory sequence proxy.
"""
import sys

from ga4gh.core import ga4gh_identify, sha512t24u
from ga4gh.vrs import models, normalize
from ga4gh.vrs.dataproxy import _DataProxy


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line.upper())
    return {k: "".join(v) for k, v in seqs.items()}


class MemProxy(_DataProxy):
    def __init__(self, seqs):
        self.by_id = {"ga4gh:SQ." + sha512t24u(s.encode()): s for s in seqs.values()}

    def get_sequence(self, identifier, start=None, end=None):
        return self.by_id[identifier][start:end]

    def get_metadata(self, identifier):
        return {"length": len(self.by_id[identifier])}


seqs = read_fasta(sys.argv[1])
dp = MemProxy(seqs)
for line in open(sys.argv[2]):
    if line.startswith("#"):
        continue
    chrom, pos, _id, ref, alts = line.split("\t")[:5]
    for alt in alts.split(","):
        if not alt or alt in ("*", ".") or alt.startswith("<") or "[" in alt or "]" in alt or alt.startswith(".") or alt.endswith("."):
            continue
        ref_u, alt_u = ref.upper(), alt.upper()
        start = int(pos) - 1
        acc = "SQ." + sha512t24u(seqs[chrom].encode())
        allele = models.Allele(
            location=models.SequenceLocation(
                sequenceReference=models.SequenceReference(refgetAccession=acc),
                start=start, end=start + len(ref_u)),
            state=models.LiteralSequenceExpression(sequence=alt_u))
        allele = normalize(allele, dp)
        print("\t".join([chrom, pos, ref_u, alt_u, ga4gh_identify(allele)]))
