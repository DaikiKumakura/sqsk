"""Synthetic gene annotations for the annotation-feature fixture (ADR-0026).

Writes genes.gff3 and genes.gtf describing the same genes, transcripts and
exons. Multi-row features (one ID on several rows) and rows without an
identifier occur on purpose.
"""
import os
import random
import sys

out = sys.argv[1]
r = random.Random(35)
gff = ["##gff-version 3"]
gtf = []
for g in range(60):
    c = r.choice(["chr1", "chr2", "chrX"])
    gs = r.randrange(1, 90000)
    st = r.choice("+-")
    gid = f"G{g:03d}"
    ntx = r.randrange(1, 4)
    ge = gs + 3000
    gff_gene = gid if r.random() > 0.05 else None  # some genes lack an ID
    gff.append(f"{c}\tsyn\tgene\t{gs}\t{ge}\t.\t{st}\t." + (f"\tID={gff_gene};Name=n{g}" if gff_gene else f"\tName=n{g}"))
    gtf.append(f'{c}\tsyn\tgene\t{gs}\t{ge}\t.\t{st}\t.\tgene_id "{gid}"; gene_name "n{g}";')
    for t in range(ntx):
        tid = f"{gid}.T{t}"
        gff.append(f"{c}\tsyn\tmRNA\t{gs}\t{ge}\t.\t{st}\t.\tID={tid};Parent={gid}")
        gtf.append(f'{c}\tsyn\ttranscript\t{gs}\t{ge}\t.\t{st}\t.\tgene_id "{gid}"; transcript_id "{tid}";')
        pos = gs
        for e in range(r.randrange(1, 4)):
            es, ee = pos, pos + r.randrange(50, 500)
            pos = ee + 100
            gff.append(f"{c}\tsyn\texon\t{es}\t{ee}\t.\t{st}\t.\tParent={tid}")
            gtf.append(f'{c}\tsyn\texon\t{es}\t{ee}\t.\t{st}\t.\tgene_id "{gid}"; transcript_id "{tid}"; exon_number "{e + 1}";')
            # CDS split over rows sharing one ID (GFF3 multi-row feature).
            gff.append(f"{c}\tsyn\tCDS\t{es}\t{ee}\t.\t{st}\t0\tID=cds-{tid};Parent={tid}")
for name, lines in (("genes.gff3", gff), ("genes.gtf", gtf)):
    with open(os.path.join(out, name), "w", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
