"""bzip2 and xz fixtures from CPython's bz2 (libbzip2) and lzma (liblzma).

Writes sample.fa and the same bytes as two concatenated bzip2 streams and as
two concatenated xz streams, so multi-stream decoding is exercised.
"""
import bz2
import json
import lzma
import os
import platform
import random
import sys

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
r = random.Random(50)
fa = "".join(f">r{i}\n" + "".join(r.choice("ACGT") for _ in range(500)) + "\n" for i in range(40)).encode()
half = len(fa) // 2
open(os.path.join(out, "sample.fa"), "wb").write(fa)
open(os.path.join(out, "sample.fa.bz2"), "wb").write(bz2.compress(fa[:half]) + bz2.compress(fa[half:]))
open(os.path.join(out, "sample.fa.xz"), "wb").write(lzma.compress(fa[:half]) + lzma.compress(fa[half:]))
json.dump({"reference": f"CPython {platform.python_version()} bz2 (libbzip2) and lzma (liblzma {lzma.LZMA_VERSION if hasattr(lzma, 'LZMA_VERSION') else 'system'})",
           "generator": "scripts/reference/gen_compression.py"}, open(os.path.join(out, "provenance.json"), "w"), sort_keys=True)
