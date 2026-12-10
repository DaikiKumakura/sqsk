#!/usr/bin/env bash
# Regenerate tests/reference-parity/exaloglog/vectors.json from the ExaLogLog
# paper's reference implementation. Requires git, curl and a JDK (17+).
# The reference sources are fetched into a temporary directory and never
# copied into this repository.
set -euo pipefail
REF_COMMIT=d55cc001d4ba521e06411cd7140475b82ee29949
HASH4J=0.20.0
here="$(cd "$(dirname "$0")" && pwd)"
out="$here/../../tests/reference-parity/exaloglog/vectors.json"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
git clone -q https://github.com/dynatrace-research/exaloglog-paper.git "$work/ref"
git -C "$work/ref" checkout -q "$REF_COMMIT"
curl -sSfL --retry 10 --retry-all-errors --retry-max-time 900 -o "$work/hash4j.jar" "https://repo1.maven.org/maven2/com/dynatrace/hash4j/hash4j/$HASH4J/hash4j-$HASH4J.jar"
mkdir "$work/classes"
javac -nowarn -d "$work/classes" -cp "$work/hash4j.jar" \
  "$work"/ref/java/src/main/java/com/dynatrace/exaloglogpaper/*.java "$here/ExaLogLogVectors.java"
cp="$work/classes:$work/hash4j.jar"
case "$(uname -s)" in MINGW*|MSYS*|CYGWIN*) cp="$(cygpath -w "$work/classes");$(cygpath -w "$work/hash4j.jar")";; esac
body="$(java -cp "$cp" ExaLogLogVectors)"
jv="$(java -version 2>&1 | head -1 | tr -d '"')"
printf '{"provenance":{"reference":"dynatrace-research/exaloglog-paper","commit":"%s","hash4j":"%s","java":"%s","generator":"scripts/reference/gen_exaloglog_vectors.sh"},%s\n' \
  "$REF_COMMIT" "$HASH4J" "$jv" "${body#\{}" > "$out"
echo "wrote $out"
