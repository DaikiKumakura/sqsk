#!/usr/bin/env bash
# Regenerate tests/reference-parity/alignment/ with samtools: the input BAM
# (written by samtools from the generated SAM) and samtools' FASTQ of it.
# Requires python3 and samtools (pinned in .github/workflows/reference-bioconda.yml);
# the development environment does not have samtools.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
out="$here/../../tests/reference-parity/alignment"
mkdir -p "$out"
python3 "$here/gen_alignment_input.py" > "$out/input.sam"
samtools view --no-PG -b -o "$out/input.bam" "$out/input.sam"
# Default samtools fastq: excludes secondary and supplementary (-F 0x900),
# restores the original orientation of reverse-strand reads, appends /1 /2.
samtools fastq --no-PG "$out/input.bam" > "$out/expected.fastq" 2> "$out/samtools_fastq.log"
printf '{"reference":"samtools","version":"%s","generator":"scripts/reference/gen_alignment_vectors.sh","command":"samtools fastq --no-PG input.bam"}\n' \
  "$(samtools --version | head -1 | cut -d' ' -f2)" > "$out/provenance.json"
echo "wrote $out"
