# SQSK — Sequence Sketch

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25033877.svg)](https://doi.org/10.5281/zenodo.25033877)

*Sketch once. Compare anywhere.*

SQSK builds persistent, mergeable probabilistic sketches of biological datasets
and stores them in a portable, checksummed binary sidecar file (`.sqsk`).
Distinct counts and other statistics can then be computed and combined
without reopening the source data.

> **Status: 0.1 (early, unstable).** The `.sqsk` wire format may change
> before 0.9. Only the features listed under *Implemented* exist; everything
> else in the roadmap is not yet available. See
> [IMPLEMENTATION_STATUS.md](IMPLEMENTATION_STATUS.md).

## Implemented in 0.1

- **Hashing**: versioned registry (XXH3-64/128, sourmash-compatible
  MurmurHash3, SHA-256, HMAC-SHA-256) with explicit hash domains.
- **ExaLogLog** (Ertl 2025): dense and sparse representations, maximum-likelihood
  estimation with bias correction, martingale estimation, merge, lossless
  reduction of `d` and `p`. Default ELL(2, 20) at p = 11: 7 KiB, about 0.80 %
  asymptotic relative standard error.
- **HyperLogLog**: Ertl's improved raw and maximum-likelihood estimators,
  hash4j-compatible register layout.
- **UltraLogLog** (Ertl 2024): ML and optimal FGRA estimators, hash4j-compatible
  state (`--sketch ull[:p]`).
- **FracMinHash** with sourmash interoperability: the `sourmash-dna` profile gives
  hash values identical to sourmash, and `export-sourmash` writes signature JSON
  that sourmash reads.
- **Theta sketch** with union, intersection and A-not-B, identical to Apache
  DataSketches (`--sketch theta[:lg_k]`). A Theta merge is a union estimate,
  not bit-identical to sketching the combined input.
- **HyperLogLog++** with the sparse representation and empirical bias
  correction, identical to Google zetasketch (`--sketch hllpp[:p[,sp]]`).
- **Bottom-k** (sourmash fixed-size MinHash, `--sketch bottomk[:k]`), exported
  as sourmash `num` signatures.
- **Set operations** `intersect` / `subtract`, and sourmash signature import
  (`import-sourmash`).
- **SetSketch1/2** (`--sketch ss1[:m]`, `ss2[:m]`) with joint maximum-likelihood
  Jaccard estimation in `compare`, implemented from the paper.
- **Count-Min** frequency sketch (`--sketch cms[:hashes,buckets]`) with the
  `frequency` command; estimates identical to Apache DataSketches Java.
- **SpaceSaving** heavy hitters (`--sketch spacesaving[:capacity]`) with the
  `top` command; counters identical to stream-lib.
- **ProbMinHash** (`--sketch pmh[:m]`): probability Jaccard of k-mer
  abundance profiles in `compare`, independent of sequencing depth.
- **Frequency spectrum** (`spectrum`) from FracMinHash with abundances:
  singletons, doubletons, histogram, richness, moments, saturation.
- **Exact small sets** of element hashes, giving exact distinct counts for small inputs.
- **Exact interval unions** (`--sketch interval-union`, default for the
  `interval` profile): covered bases of BED/GFF3/GTF intervals, with exact
  merge, comparison, intersection and difference, identical to bedtools.
- **`.sqsk` container**: 32-byte header, RFC 8785 canonical JSON metadata,
  block directory, CRC32C on every structure, SHA-256 footer, random access,
  zstd/gzip/uncompressed blocks, decompression limits.
- **Inputs**: FASTA, FASTQ, SAM, BAM and CRAM (reads in original orientation, primary records only, identical to `samtools fastq`), VCF and BCF (normalised alleles, identical to `bcftools norm`), BED, GFF3 and GTF, plain, gzip, BGZF / concatenated gzip, zstd, bzip2, xz, or stdin.
- **Profiles**: `dna-kmer` (canonical or forward k-mers), `rna-kmer`, `protein-kmer`, `translated-kmer`, `read-sequence`, `read-id`, `sourmash-dna`, `alignment-position`, `alignment-record`, `fragment`, `variant-allele`, `variant-genotype`, `variant-sv`, `variant-vrs`, `interval`, `annotation-feature`.
- **CLI**: `build`, `stats`, `inspect`, `verify`, `merge`, `compare`, `export-sourmash`, `completion`.

## Verification

- ExaLogLog register states match the paper's reference implementation byte
  for byte, and estimates match to 1e-9 relative.
- HyperLogLog states match hash4j 0.20.0 byte for byte, and ML estimates match to 1e-7.
- Hashes match `mmh3`, `xxhash`, `sourmash` and Python `hashlib`.
- Accuracy simulations use tolerances fixed before running (bias, RMSE, 95 % interval coverage).
- Every single-byte corruption of a container is detected.

Details are in [VALIDATION_REPORT.md](VALIDATION_REPORT.md) and
[DECISIONS.md](DECISIONS.md).

## Quick start

```bash
cargo install --path crates/sqsk-cli

sqsk build reads.fastq.gz -k 31 -o reads.sqsk        # canonical 31-mers
sqsk stats reads.sqsk                                # exact counts + estimates
sqsk stats --json a.sqsk                             # machine-readable
sqsk merge a.sqsk b.sqsk -o ab.sqsk                  # union of compatible sketches
sqsk verify reads.sqsk --source reads.fastq.gz       # integrity and source digest
sqsk inspect reads.sqsk                              # container structure
sqsk compare a.sqsk b.sqsk                           # Jaccard / containment
sqsk build g.fa --profile sourmash-dna -k 21 -o g.sqsk
sqsk export-sourmash g.sqsk -o g.sig                 # sourmash signature
```

Sketches are comparable only when profile, parameters and hash domain are
identical; `merge` refuses anything else (exit code 4).

## Building from source

Rust 1.100 (pinned in `rust-toolchain.toml`). No C compiler is required.

```bash
cargo test --workspace --release
```

## Important caveats

- Exact statistics (records, bases, elements with multiplicity) and estimates
  are reported separately, never mixed.
- Reported intervals use the asymptotic theoretical error. Below about 200
  elements per register they are conservative (wider than necessary).
- Hashing biological data does not anonymise it.

## License

Licensed under either of [Apache License 2.0](LICENSE-APACHE) or [MIT](LICENSE-MIT) at your option.

## Citation

Cite SQSK with the concept DOI [10.5281/zenodo.25033877](https://doi.org/10.5281/zenodo.25033877), which resolves to the latest release; each release also has its own DOI on Zenodo. `CITATION.cff` has the details.
