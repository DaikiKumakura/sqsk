# Changelog

## Unreleased
- SAM and BAM input (`build` detects them): reads in their original orientation, primary records only, identical to `samtools fastq` (verified against samtools 1.25), so k-mer, read-sequence and read-id sketches of a BAM equal those of its FASTQ.
- `alignment-position` profile (`--profile alignment-position --anchor five-prime|leftmost`): reference, position and strand of mapped primary alignments; the default anchor is the unclipped 5' end used for duplicate marking. Positions verified against bedtools 2.31.1.
- SAM/BAM record filters `--exclude-duplicates`, `--exclude-qcfail`, `--min-mapq`, `--read-group` (off by default), recorded per source as `record_filter`; differently filtered sets are not compared or merged.
- VCF and BCF input with the `variant-allele` profile: multiallelic records split; with `--reference` alleles are checked and left-aligned (identical to bcftools 1.25 `norm -m-any -f`), otherwise trimmed only (a separate profile).
- `variant-genotype` profile: one element per sample genotype and allele, with phase, missing calls and other ALTs (`o`) kept explicit; equal to bcftools 1.25 split genotypes once `o` is read as 0.
- BED, GFF3 and GTF input with the `interval` profile: one element per `(contig, start, end)` record in 0-based half-open coordinates (GFF3/GTF converted), so the three formats give equal sketches.
- `interval-union` sketch (block 0x0005, default for the `interval` profile): the exact union of the intervals, reporting covered bases (distinct genomic positions). Merge, `compare`, `intersect` and `subtract` stay exact. Identical to bedtools 2.31.1 `merge`, `intersect` and `subtract`.
- CRAM input (`--reference ref.fa` unless the CRAM embeds its reference): the same reads as from BAM, identical to samtools 1.25 `fastq`, for every alignment profile. A reference that lacks a header sequence, has another length or other bases (slice MD5) is an error.
- `protein-kmer` and `translated-kmer` profiles (`-k` in residues): amino-acid k-mers of protein sequences, and of the six-frame translation of DNA with the standard genetic code. Hashed with the sourmash hash (seed 42), their hashes equal sourmash 4.9.4 protein MinHash hashes (`add_protein`, and `add_sequence` on DNA).
- `rna-kmer` profile: k-mers over A, C, G, U; forward by default (`--canonical` for canonical k-mers), T read as U unless `--reject-t`.
- bzip2 and xz inputs are decoded (pure Rust; concatenated streams, as pbzip2 and multi-stream xz write) instead of rejected.
- `variant-vrs` profile (VCF/BCF with `--reference`): GA4GH VRS 2.0 Allele identifiers (`ga4gh:VA.`), with fully-justified normalisation, reference length expressions and refget sequence accessions; every identifier equals vrs-python 2.3.3 `ga4gh_identify`. It is a separate profile from the VCF-style `variant-allele`.
- `variant-sv` profile (VCF/BCF): precise structural variants, i.e. symbolic alleles with their extent (INFO/END or SVLEN) and breakend junctions, with both mate records of a junction giving one element. Imprecise calls (IMPRECISE, CIPOS, CIEND), unknown extents, single breakends and breakends with inserted bases are filtered, never collapsed. Distinct identities equal those derived from bcftools 1.25 `query`.
- VCF/BCF read errors now include their cause (e.g. a header definition that conflicts with the VCF standard).
- `alignment-record` profile (SAM/BAM/CRAM): one element per mapped record, including secondary and supplementary ones: read name, segment, reference, POS, strand and canonical CIGAR (`=`/`X` as `M`, adjacent operations joined). Distinct records equal `samtools view -F 0x4` after the same canonicalisation.
- `fragment` profile (SAM/BAM/CRAM): one element per properly paired primary READ1, made of the unclipped 5' ends and strands of both mates (the mate's from RNEXT/PNEXT/MC, so `samtools fixmate -m` is required). Distinct fragments equal those samtools 1.25 `markdup` keeps.
- `annotation-feature` profile (`--feature-type gene` by default): distinct stable identifiers of GFF3/GTF features of one type (GFF3 `ID`, GTF `gene_id` / `transcript_id` / `<type>_id`); rows without an identifier are counted as filtered. Identifiers equal those listed by gffutils 0.13.

## 0.4.0 — 2026-12-10
- Count-Min frequency sketch (`cms[:hashes,buckets]`, block 0x0302; default 5 x 2719) and the `frequency` command, which reports estimates, upper bounds and exact-set membership for the elements of a query sequence. Estimates and bounds are identical to Apache DataSketches Java 9.1.0. A Count-Min block reports no distinct count (status `NotApplicable`).
- SpaceSaving heavy hitters (`spacesaving[:capacity]`, block 0x0303; default 1024) and the `top` command; `frequency` also reports SpaceSaving bounds. Counters are identical to stream-lib 2.9.8 `StreamSummary`; merge follows parallel SpaceSaving.
- Sampled frequency spectrum (`spectrum` command on `fmh-abund` sketches): singletons, doubletons, histogram, richness, frequency moments with standard errors, abundance distribution, saturation and Good–Turing coverage.
- ProbMinHash (`pmh[:m]`, block 0x0207; default 1024) with the probability Jaccard `J_P` and its standard error in `compare`; weights are exact multiplicities, so `J_P` is unchanged by sequencing depth. ProbMinHash blocks cannot be merged.
- Provenance-aware merge: metadata records the observation scope (digests of the source bytes). Merging the same source twice is idempotent; disjoint sources are summed; partially overlapping or unknown sources refuse additive sketches unless `merge --drop-additive`, which keeps only the set sketches and records what was dropped.
- Reference fixture downloads retry on transient HTTP errors.

## 0.3.1 — 2026-12-10
- Metadata only: `CITATION.cff` gives a single license string so that Zenodo can archive the release (0.3.0 was rejected). The code is identical to 0.3.0 and remains dual-licensed MIT OR Apache-2.0.

## 0.3.0 — 2026-12-10
- SetSketch1 and SetSketch2 (`ss1[:m]`, `ss2[:m]`, blocks 0x0203/0x0204) with the corrected cardinality estimator and joint maximum-likelihood Jaccard in `compare`; implemented from Ertl (2021) and verified statistically (no usable reference implementation).
- Release builds check integer overflow. Fixed a panic (debug) on a crafted ExaLogLog payload found by fuzzing and two intermediate underflows with correct wrapped results.
- `spec/metadata.schema.json` (JSON Schema 2020-12) for container metadata, validated against every producer path.
- Golden containers in `tests/golden/` that later releases must keep reading identically.
- Calibration test: reported 95 % intervals cover the true count at the nominal rate for every cardinality sketch.
- Pre-release review: SetSketch base now >= 1.001 (a crafted base just above 1 made the estimator loop for hours); the update compares integer register values only; the joint ML search brackets on a grid first; fuzzing has a per-input timeout.
- Robustness: property tests for corrupted payloads and containers, cargo-fuzz targets (`fuzz/`) and a weekly fuzzing workflow.
- Fixed: descriptor parameters are compared in canonical form (integral floats).

## 0.2.0 — 2026-12-10
- Fixed: sourmash `max_hash` now truncates like sourmash's Rust core (it was off by one for many scaled values above 2048).
- `intersect` and `subtract` (exact, FracMinHash and Theta sketches); derived sets record unknown exact statistics.
- `import-sourmash`: reads sourmash DNA signatures (plain, gzip or zstd; multi-record), verifying each md5sum.
- Bottom-k (`bottomk[:k]`, `bottomk-abund[:k]`, block 0x0201), identical to sourmash num MinHash; exported by `export-sourmash`.
- HyperLogLog++ (`hllpp[:p[,sp]]`, block 0x0105), identical to zetasketch 0.1.0.
- Theta sketch (`theta[:lg_k]`, block 0x0205) with set operations, identical to Apache DataSketches 5.2.0.
- FracMinHash sketch (`fmh[:scaled]`, `fmh-abund[:scaled]`, block 0x0202), `sourmash-dna` profile, `export-sourmash` and `compare` commands; hashes identical to sourmash 4.9.4.
- UltraLogLog sketch (`--sketch ull[:p]`, block 0x0104), byte-identical to hash4j 0.20.0.

## 0.1.0 — 2026-12-09
First release. The scope is listed in IMPLEMENTATION_STATUS.md.
- Hash registry; ExaLogLog; HyperLogLog; exact small sets.
- `.sqsk` container format 0.1.
- FASTA/FASTQ inputs; dna-kmer, read-sequence and read-id profiles.
- CLI: build, stats, inspect, verify, merge, completion.
