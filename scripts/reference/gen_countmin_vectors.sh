#!/usr/bin/env bash
# Regenerate tests/reference-parity/countmin/vectors.json with Apache
# DataSketches Java. Requires curl and JDK 25 (datasketches-java 9.x); CI
# provides it (actions/setup-java), the development environment does not.
set -euo pipefail
DS=9.1.0
M=https://repo1.maven.org/maven2
here="$(cd "$(dirname "$0")" && pwd)"
out="$here/../../tests/reference-parity/countmin/vectors.json"
mkdir -p "$(dirname "$out")"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
curl -sSfL --retry 10 --retry-all-errors --retry-max-time 900 -o "$work/ds.jar" "$M/org/apache/datasketches/datasketches-java/$DS/datasketches-java-$DS.jar"
mkdir "$work/classes"
javac -nowarn -d "$work/classes" -cp "$work/ds.jar" "$here/CountMinVectors.java"
body="$(java -cp "$work/classes:$work/ds.jar" CountMinVectors)"
jv="$(java -version 2>&1 | head -1 | tr -d '"')"
printf '{"provenance":{"reference":"org.apache.datasketches:datasketches-java","version":"%s","java":"%s","generator":"scripts/reference/gen_countmin_vectors.sh"},%s\n' \
  "$DS" "$jv" "${body#\{}" > "$out"
echo "wrote $out"
