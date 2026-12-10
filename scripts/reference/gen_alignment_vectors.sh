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
printf '{"reference":"samtools %s, bedtools %s","generator":"scripts/reference/gen_alignment_vectors.sh","commands":["samtools fastq input.bam","samtools view -b -F 0x904 input.bam | bedtools bamtobed -cigar"]}\n' \
  "$(samtools --version | sed -n 1p | cut -d" " -f2)" "$(bedtools --version | cut -d" " -f2)" > "$out/provenance.json"
echo "wrote $out"
