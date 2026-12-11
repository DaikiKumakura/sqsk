#!/usr/bin/env bash
# Interval parity fixture (ADR-0025): bedtools from bioconda, run in CI.
set -euxo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
out="${1:-tests/reference-parity/interval}"
mkdir -p "$out"
python3 "$here/gen_interval_input.py" "$out"
export LC_ALL=C
m() { bedtools sort -i "$1" | bedtools merge -i -; }
m "$out/a.bed" > "$out/expected_merged_a.bed"
m "$out/a.gff3" > "$out/expected_merged_a_gff3.bed"
m "$out/a.gtf" > "$out/expected_merged_a_gtf.bed"
m "$out/b.bed" > "$out/expected_merged_b.bed"
cat "$out/a.bed" "$out/b.bed" | grep -v -e '^#' -e '^track' > "$out/ab.tmp"
m "$out/ab.tmp" > "$out/expected_union_ab.bed"
bedtools intersect -a "$out/expected_merged_a.bed" -b "$out/expected_merged_b.bed" \
  | bedtools sort -i - | bedtools merge -i - > "$out/expected_intersect_ab.bed"
bedtools subtract -a "$out/expected_merged_a.bed" -b "$out/expected_merged_b.bed" \
  | bedtools sort -i - | bedtools merge -i - > "$out/expected_subtract_ab.bed"
rm -f "$out/ab.tmp"
# Distinct (contig, start, end) records of a.
grep -v -e '^#' -e '^track' "$out/a.bed" | cut -f1-3 | sort -u | wc -l | tr -d ' ' > "$out/expected_distinct_a.txt"
# Annotation features: identifiers listed by gffutils.
python3 "$here/gen_feature_input.py" "$out"
f() { python3 "$here/feature_ids.py" "$out/$1" "$2" "$3" > "$out/expected_ids_$4.txt"; }
f genes.gff3 gene ID gff3_gene
f genes.gff3 mRNA ID gff3_mrna
f genes.gff3 CDS ID gff3_cds
f genes.gtf gene gene_id gtf_gene
f genes.gtf transcript transcript_id gtf_transcript
printf '{"reference":"%s","generator":"scripts/reference/gen_interval_vectors.sh","commands":["bedtools sort -i X | bedtools merge -i -","bedtools intersect -a A -b B | sort | merge","bedtools subtract -a A -b B | sort | merge","cut -f1-3 | sort -u | wc -l"]}\n' \
  "$(bedtools --version); gffutils $(python3 -c 'import gffutils; print(gffutils.__version__)')" > "$out/provenance.json"
echo "wrote $out"
