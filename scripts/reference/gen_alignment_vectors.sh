#!/usr/bin/env bash
# Regenerate tests/reference-parity/alignment/ with samtools: the input BAM
# (written by samtools from the generated SAM) and samtools' FASTQ of it.
# Requires python3 and samtools (pinned in .github/workflows/reference-bioconda.yml);
# the development environment does not have samtools.
set -euxo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
out="$here/../../tests/reference-parity/alignment"
mkdir -p "$out"
python3 "$here/gen_alignment_input.py" > "$out/input.sam"
samtools view --no-PG -b -o "$out/input.bam" "$out/input.sam"
# Default samtools fastq: excludes secondary and supplementary (-F 0x900),
# restores the original orientation of reverse-strand reads, appends /1 /2.
samtools fastq "$out/input.bam" > "$out/expected.fastq"
# Mapped primary alignments (-F 0x904) as aligned spans from bedtools.
samtools view -b -F 0x904 "$out/input.bam" | bedtools bamtobed -cigar -i stdin \
  | python3 "$here/alignment_positions.py" > "$out/expected_positions.tsv"
# Filtered: --exclude-duplicates --exclude-qcfail --min-mapq 20 --read-group rg1
samtools view -b -F 0x600 -q 20 -e '[RG]=="rg1"' "$out/input.bam" | samtools fastq - > "$out/expected_filtered.fastq"
samtools view -b -F 0xF04 -q 20 -e '[RG]=="rg1"' "$out/input.bam" | bedtools bamtobed -cigar -i stdin \
  | python3 "$here/alignment_positions.py" > "$out/expected_positions_filtered.tsv"
# CRAM: reference-based and with embedded reference; samtools fastq of each.
python3 "$here/gen_alignment_reference.py" "$out/input.sam" > "$out/ref.fa"
samtools view --no-PG -C -T "$out/ref.fa" -o "$out/input.cram" "$out/input.bam"
samtools view --no-PG -C -T "$out/ref.fa" --output-fmt-option embed_ref=1 -o "$out/input_embed.cram" "$out/input.bam"
samtools fastq --reference "$out/ref.fa" "$out/input.cram" > "$out/expected_cram.fastq"
rm -f "$out/ref.fa.fai"
# Fragments: mate fields and MC tags from samtools fixmate -m; distinct
# fragments are the properly paired primary READ1 records markdup keeps.
python3 "$here/gen_fragment_input.py" > "$out/fragments_raw.sam"
samtools fixmate --no-PG -m "$out/fragments_raw.sam" - | samtools sort --no-PG -o "$out/fragments.bam" -
samtools view --no-PG -h "$out/fragments.bam" > "$out/fragments.sam"
rm -f "$out/fragments_raw.sam"
samtools markdup --no-PG "$out/fragments.bam" - | samtools view -c -f 0x43 -F 0xD0C - > "$out/expected_fragments_distinct.txt"
samtools view -c -f 0x43 -F 0x90C "$out/fragments.bam" > "$out/expected_fragments_candidates.txt"
# Alignment records: every mapped record, canonical text, distinct count.
samtools view -F 0x4 "$out/input.bam" | python3 "$here/alignment_records.py" | LC_ALL=C sort -u | wc -l | tr -d ' ' > "$out/expected_records_distinct.txt"
printf '{"reference":"samtools %s, bedtools %s","generator":"scripts/reference/gen_alignment_vectors.sh","commands":["samtools fastq input.bam","samtools view -b -F 0x904 input.bam | bedtools bamtobed -cigar","samtools view -b -F 0x600 -q 20 -e '[RG]=="rg1"' input.bam | samtools fastq","samtools view -b -F 0xF04 -q 20 -e '[RG]=="rg1"' input.bam | bedtools bamtobed -cigar"]}\n' \
  "$(samtools --version | sed -n 1p | cut -d" " -f2)" "$(bedtools --version | cut -d" " -f2)" > "$out/provenance.json"
echo "wrote $out"
