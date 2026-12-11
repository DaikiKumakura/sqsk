# FracMinHash signature benchmark: one Windows workload

On 2026-12-11, an SQSK release build of commit `a26729e5a0b6c77ebd51f447cd963c24671acff7` and sourmash 4.9.4 produced identical ordered lists of 100,037 hashes on the synthetic FASTA below. Building **and exporting** with SQSK took a median 0.450323 s, versus 2.019658 s for sourmash to write a signature. These are warmed end-to-end CLI timings, including startup and I/O, not estimates of algorithm speed. This single fixture and machine establish neither a general performance guarantee nor a regression threshold.

## Reproduce the input and check correctness first

The run used Windows 11 x86-64 (build 26300), AMD64 family 25 model 117, Rust 1.100.1 (Windows GNU target), Python 3.12.16, and sourmash 4.9.4. From a **separate clean checkout at the measured commit**, using the locked dependencies available in the Cargo cache, build to a fresh temporary target directory:

```powershell
cargo build --locked --offline --release -p sqsk-cli --target-dir $target
$sqsk = Join-Path $target 'release\sqsk.exe'
```

Here `$target` is a new absolute directory chosen by the caller. The tested binary's SHA-256 was `c302686a36f1145729fd61ed2cdd203dd5b4d9315f7b4ee39cd23d9aca63c5c0`; reproducing the results does not require byte-identical binaries. In a fresh, empty working directory, run this generator with the specified Python version:

```python
from pathlib import Path
from random import Random
from hashlib import sha256

rng = Random(20261211)
path = Path("input.fa")
with path.open("xb") as f:
    for i in range(2000):
        f.write((f">r{i}\n" + "".join(rng.choices("ACGT", k=5000)) + "\n").encode("ascii"))
assert path.stat().st_size == 10014890
assert sha256(path.read_bytes()).hexdigest() == "4fbcc5b6b203f143e6f1dd72febe7a67727ba9aefbe1ded64991a15a0429bf28"
```

Run the three commands from the fixture directory. B denotes the first command alone; E denotes the first and second, serially; R denotes the third. Only E and R end in the same output format. Neither retained abundance.

```powershell
& $sqsk build input.fa --profile sourmash-dna -k 21 --sketch fmh:100 -o out.sqsk
& $sqsk export-sourmash out.sqsk -o out.sig
python -B -m sourmash sketch dna -p k=21,scaled=100,noabund,seed=42 -o ref.sig input.fa
```

Reproduce the signature check in Python. File metadata unrelated to the sketch is not part of this comparison.

```python
import json
from pathlib import Path

def sketch(path):
    return json.loads(Path(path).read_text())[0]["signatures"][0]

a, b = sketch("out.sig"), sketch("ref.sig")
assert all(a[k] == b[k] for k in ("ksize", "max_hash", "mins", "seed", "md5sum", "molecule"))
assert len(a["mins"]) == 100037 and a["md5sum"] == "5f58533b312ca72d369176fa707d7b3e"
```

## Six timed trials

E and R were warmed once before measuring; each trial below used fresh processes and all six possible orders occurred once. Before each individual command, only its previous output in the temporary directory was removed, outside the timer. The driver used Python `time.perf_counter()` from immediately before `subprocess.Popen` through `communicate()`, discarded standard output, captured standard error, and checked the exit code. Memory is Windows `GetProcessMemoryInfo` peak working set in bytes, queried before closing the process handle. For E, sum the two command times and take the larger individual peak; this is not cumulative memory allocation or a simultaneous process-tree measurement.

| Trial | Order | B (s) | B (bytes) | E (s) | E (bytes) | R (s) | R (bytes) |
|---:|:---|---:|---:|---:|---:|---:|---:|
| 1 | B, R, E | 0.405221 | 13156352 | 0.451695 | 13471744 | 1.947613 | 114212864 |
| 2 | R, E, B | 0.408628 | 13152256 | 0.448951 | 13471744 | 1.995345 | 114487296 |
| 3 | E, B, R | 0.408037 | 13197312 | 0.453022 | 13471744 | 2.007288 | 114540544 |
| 4 | B, E, R | 0.386957 | 13127680 | 0.401135 | 13471744 | 2.081119 | 114708480 |
| 5 | E, R, B | 0.409399 | 13135872 | 0.443242 | 13471744 | 2.032027 | 114380800 |
| 6 | R, B, E | 0.405483 | 13168640 | 0.454381 | 13467648 | 2.042323 | 114831360 |

The median times were 0.406760 s (B), 0.450323 s (E), and 2.019658 s (R); median per-process peak working sets were 12.54, 12.85, and 109.21 MiB, respectively (1 MiB = 1,048,576 bytes). No later commit, other platform, real dataset, or other sketch profile was measured here.
