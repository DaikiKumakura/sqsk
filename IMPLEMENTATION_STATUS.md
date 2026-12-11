# Implementation status

The complete specification is the 1.0 scope (ADR-0001). This file lists what
exists in the current release. The machine-readable matrix with evidence is
[`requirements.yaml`](requirements.yaml).

| Area | 0.1 | Planned |
|---|---|---|
| Hash registry | XXH3-64/128, sourmash MurmurHash3, SHA-256, HMAC-SHA-256 | — |
| ExaLogLog | complete (dense, sparse, ML, martingale, merge, reduce) | 128-bit hash analysis, aligned block type 0.4 |
| HyperLogLog | complete (dense, improved raw, ML, merge, reduce) | — |
| Exact small set | complete | exact frequency histogram 0.4 |
| UltraLogLog | complete (ML, optimal FGRA, merge, downsize; hash4j parity) | — |
| FracMinHash (DNA) + sourmash JSON export/import | complete (sourmash 4.9.4 parity) | protein/Dayhoff/HP, manifests, ZIP |
| Theta | complete (union, intersection, A-not-B; DataSketches parity) | DataSketches binary format interop |
| HyperLogLog++ | complete (sparse + normal, bias correction; zetasketch parity) | merge across precisions; zetasketch proto interop |
| Bottom-k (sourmash num MinHash) | complete (sourmash parity) | — |
| k-hash MinHash | not implemented (deferred, ADR-0012) | — |
| SetSketch1/2, joint ML estimation | complete (from the paper; statistical verification, no reference implementation) | — |
| Interval calibration | verified for all cardinality sketches (95 % coverage test) | — |
| Count-Min | complete (`cms`, `frequency` command; DataSketches Java 9.1.0 parity) | DataSketches binary format interop |
| SpaceSaving | complete (`spacesaving`, `top` command; stream-lib parity; parallel merge) | — |
| Sampled frequency spectrum | complete (`spectrum` command on `fmh-abund`; fixed threshold; sourmash sample parity, statistical verification) | adaptive sampling; provenance-aware merge with the DAG |
| ProbMinHash | complete (`pmh`, probability Jaccard in `compare`; from the paper, statistical verification; merge rejected) | weighted Jaccard `sum min / sum max` (BagMinHash-type) if needed |
| Provenance | parents, observation scope (source byte digests), overlap-aware merge (`merge --drop-additive`) | dataset/shard IDs, logical digests, transformation IDs, accessions, redaction, deterministic-build mode |
| Container format | header, canonical metadata, directory, codecs, CRC32C, SHA-256 | — (JSON Schema `spec/metadata.schema.json`, golden files `tests/golden/`, fuzzing `fuzz/`) |
| Input formats | FASTA, FASTQ, SAM, BAM (plain, gzip, BGZF, zstd, bzip2, xz, stdin; SAM/BAM reads identical to samtools 1.25 `fastq`), CRAM (external or embedded reference), VCF, BCF, BED, GFF3, GTF | AIRR, H5AD, MTX, mzML, mzIdentML, TSV/CSV, Parquet/Arrow |
| Profiles | dna-kmer, rna-kmer, protein-kmer, translated-kmer (sourmash parity), read-sequence, read-id, sourmash-dna, alignment-position (leftmost / unclipped 5'), fragment (markdup pair signature), alignment-record, variant-allele (left-aligned with reference / trim-only), variant-genotype, variant-sv (precise symbolic SVs and breakend junctions), variant-vrs (VRS 2.0 identifiers; vrs-python parity), interval (with the exact `interval-union` sketch; bedtools 2.31.1 parity), annotation-feature (GFF3/GTF identifiers; gffutils parity) | remaining section 8.1 profiles 0.5 |
| CLI | build, stats, inspect, verify, merge, compare, intersect, subtract, export-sourmash, import-sourmash, frequency, top, spectrum, completion | remaining commands by 0.9 |
| Python / R / C ABI / DuckDB | not implemented | 0.6 |
| Catalog, index, cube | not implemented | 0.7 |
| Remote I/O, distributed, workflow integrations | not implemented | 0.8 |
| Reports, UI, benchmarks, packaging | not implemented | 0.9 |

## Known limitations of 0.1

- Single-threaded build: about 14 Mbp/s for canonical 31-mers (100 Mbp in 7 s on one core of the development machine).
- One profile per file; build one file per k.
- zstd input must be a single frame.
- Performance thresholds have not yet been defined against reference tools (section 32).
