#!/usr/bin/env bash
# Structural-variant fixture (ADR-0030): bcftools from bioconda, run in CI.
set -euxo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
out="${1:-tests/reference-parity/variant}"
python3 "$here/gen_sv_input.py" > "$out/sv.vcf"
bcftools view --no-version -Ob -o "$out/sv.bcf" "$out/sv.vcf"
bcftools query -f '%CHROM\t%POS\t%ALT\t%INFO/END\t%INFO/SVLEN\t%INFO/IMPRECISE\t%INFO/CIPOS\t%INFO/CIEND\n' "$out/sv.bcf" \
  | python3 "$here/sv_elements.py" > "$out/expected_sv_distinct.txt"
