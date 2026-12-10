#!/usr/bin/env bash
# Regenerate tests/reference-parity/hyperloglog/vectors.json with hash4j.
# Requires curl and a JDK (17+).
set -euo pipefail
HASH4J=0.20.0
here="$(cd "$(dirname "$0")" && pwd)"
out="$here/../../tests/reference-parity/hyperloglog/vectors.json"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
curl -sSfL --retry 10 --retry-all-errors --retry-max-time 900 -o "$work/hash4j.jar" "https://repo1.maven.org/maven2/com/dynatrace/hash4j/hash4j/$HASH4J/hash4j-$HASH4J.jar"
mkdir "$work/classes"
javac -nowarn -d "$work/classes" -cp "$work/hash4j.jar" "$here/HyperLogLogVectors.java"
cp="$work/classes:$work/hash4j.jar"
case "$(uname -s)" in MINGW*|MSYS*|CYGWIN*) cp="$(cygpath -w "$work/classes");$(cygpath -w "$work/hash4j.jar")";; esac
body="$(java -cp "$cp" HyperLogLogVectors)"
jv="$(java -version 2>&1 | head -1 | tr -d '"')"
printf '{"provenance":{"reference":"com.dynatrace.hash4j:hash4j","version":"%s","java":"%s","generator":"scripts/reference/gen_hyperloglog_vectors.sh"},%s\n' \
  "$HASH4J" "$jv" "${body#\{}" > "$out"
echo "wrote $out"
