#!/usr/bin/env bash
# Regenerate tests/reference-parity/hllpp/vectors.json with zetasketch.
# Requires curl and a JDK (17+).
set -euo pipefail
ZETA=0.1.0
M=https://repo1.maven.org/maven2
here="$(cd "$(dirname "$0")" && pwd)"
out="$here/../../tests/reference-parity/hllpp/vectors.json"
mkdir -p "$(dirname "$out")"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
fetch() { curl -sSfL --retry 10 --retry-all-errors --retry-max-time 900 -o "$work/$2.jar" "$M/$1"; }
fetch "com/google/zetasketch/zetasketch/$ZETA/zetasketch-$ZETA.jar" zetasketch
fetch "it/unimi/dsi/fastutil/8.2.2/fastutil-8.2.2.jar" fastutil
fetch "com/google/guava/guava/28.0-jre/guava-28.0-jre.jar" guava
fetch "com/google/protobuf/protobuf-java/3.8.0/protobuf-java-3.8.0.jar" protobuf
mkdir "$work/classes"
jars="$work/zetasketch.jar:$work/fastutil.jar:$work/guava.jar:$work/protobuf.jar"
sep=":"
case "$(uname -s)" in MINGW*|MSYS*|CYGWIN*)
  jars="$(for j in zetasketch fastutil guava protobuf; do printf '%s;' "$(cygpath -w "$work/$j.jar")"; done)"
  sep=";";;
esac
javac -nowarn -d "$work/classes" -cp "$jars" "$here/HllppVectors.java"
cls="$work/classes"
case "$(uname -s)" in MINGW*|MSYS*|CYGWIN*) cls="$(cygpath -w "$cls")";; esac
body="$(java -cp "$cls$sep$jars" HllppVectors)"
jv="$(java -version 2>&1 | head -1 | tr -d '"')"
printf '{"provenance":{"reference":"com.google.zetasketch:zetasketch","version":"%s","java":"%s","generator":"scripts/reference/gen_hllpp_vectors.sh"},%s\n' \
  "$ZETA" "$jv" "${body#\{}" > "$out"
echo "wrote $out"
