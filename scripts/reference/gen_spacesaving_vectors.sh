#!/usr/bin/env bash
# Regenerate tests/reference-parity/spacesaving/vectors.json with stream-lib.
# Requires curl and a JDK (17+).
set -euo pipefail
SL=2.9.8
here="$(cd "$(dirname "$0")" && pwd)"
out="$here/../../tests/reference-parity/spacesaving/vectors.json"
mkdir -p "$(dirname "$out")"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
curl -sSfL --retry 10 --retry-all-errors --retry-max-time 900 -o "$work/sl.jar" "https://repo1.maven.org/maven2/com/clearspring/analytics/stream/$SL/stream-$SL.jar"
mkdir "$work/classes"
javac -nowarn -d "$work/classes" -cp "$work/sl.jar" "$here/SpaceSavingVectors.java"
cp="$work/classes:$work/sl.jar"
case "$(uname -s)" in MINGW*|MSYS*|CYGWIN*) cp="$(cygpath -w "$work/classes");$(cygpath -w "$work/sl.jar")";; esac
body="$(java -cp "$cp" SpaceSavingVectors)"
jv="$(java -version 2>&1 | head -1 | tr -d '"')"
printf '{"provenance":{"reference":"com.clearspring.analytics:stream (StreamSummary)","version":"%s","java":"%s","generator":"scripts/reference/gen_spacesaving_vectors.sh"},%s\n' \
  "$SL" "$jv" "${body#\{}" > "$out"
echo "wrote $out"
