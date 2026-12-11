#!/usr/bin/env bash
# Variant parity fixture (ADR-0020): bcftools from bioconda, run in CI.
set -euxo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
out="${1:-tests/reference-parity/variant}"
mkdir -p "$out"
python3 "$here/gen_variant_input.py" "$out"
samtools faidx "$out/ref.fa"
bcftools view --no-version -Ob -o "$out/input.bcf" "$out/input.vcf"
# Reference-aware: split multiallelics, trim, left-align; REF checked.
bcftools norm --no-version -m-any -f "$out/ref.fa" -c e "$out/input.vcf" > "$out/expected_norm_ref.vcf"
# Without reference: split only (as bcftools does without -f).
bcftools norm --no-version -m-any "$out/input.vcf" > "$out/expected_norm_noref.vcf"
# VRS identifiers (vrs-python, pinned in the workflow) for every sequence ALT.
python3 "$here/vrs_ids.py" "$out/ref.fa" "$out/input.vcf" > "$out/expected_vrs.tsv"
rm -f "$out/ref.fa.fai"
bash "$here/gen_sv_vectors.sh" "$out"
printf '{"reference":"bcftools %s","generator":"scripts/reference/gen_variant_vectors.sh","commands":["bcftools norm -m-any -f ref.fa -c e input.vcf","bcftools norm -m-any input.vcf"]}\n' \
  "$(bcftools --version | sed -n 1p | cut -d" " -f2)" > "$out/provenance.json"
echo "wrote $out"
