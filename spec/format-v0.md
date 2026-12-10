# SQSK container format, version 0.1 (unstable)

Status: unstable until format freeze at SQSK 0.9. Readers reject other major versions.

## Conventions
All integers are little-endian, all offsets are absolute byte offsets from the
start of the file, and CRC32C is the Castagnoli CRC (as in iSCSI, RFC 3720).

## Layout

| Offset | Size | Content |
|---|---|---|
| 0 | 32 | Fixed header |
| 32 | L | Metadata: canonical JSON (RFC 8785), UTF-8 |
| 32+L | 4 | CRC32C of the metadata bytes |
| D | 40·n | Block directory (D = directory offset, n = block count) |
| D+40n | 4 | CRC32C of the directory bytes |
| … | … | Payload blocks (stored bytes) |
| end−32 | 32 | Footer: SHA-256 of all preceding bytes |

The metadata and directory checksums are additions to the specification. They
let a reader verify every structure it reads through HTTP range requests
without hashing the whole file.

### Fixed header (32 bytes)

| Offset | Type | Field |
|---:|---|---|
| 0 | byte[4] | Magic `SQSK` |
| 4 | u16 | Major version (0) |
| 6 | u16 | Minor version (1) |
| 8 | u32 | Flags (must be 0 in 0.1) |
| 12 | u32 | Metadata byte length L |
| 16 | u32 | Block count n |
| 20 | u64 | Directory offset D |
| 28 | u32 | CRC32C of bytes 0–27 |

### Directory entry (40 bytes)

| Offset | Type | Field |
|---:|---|---|
| 0 | u16 | Block type |
| 2 | u16 | Profile id (index into metadata `profiles`) |
| 4 | u16 | Codec (0 uncompressed, 1 zstd, 2 gzip) |
| 6 | u16 | Flags (bit 0: required) |
| 8 | u64 | Payload offset |
| 16 | u64 | Stored length |
| 24 | u64 | Uncompressed length |
| 32 | u32 | CRC32C of the stored bytes |
| 36 | u32 | Reserved, must be 0 |

Payloads must lie between the directory checksum and the footer, and must not
overlap. A reader must reject the file if a required block has an unknown
type or codec. Unknown optional blocks are skipped. A copy (decode then
re-encode) preserves unknown optional blocks with a known codec and the
metadata `extensions`; a merge drops them, because their contents cannot be
combined.

Block type ranges:

| Range | Use |
|---|---|
| 0x0001–0x0004 | Exact statistics, exact small set, provenance, reference metadata |
| 0x0101–0x0105 | Cardinality sketches |
| 0x0201–0x0207 | Similarity sketches |
| 0x0301–0x0304 | Frequency sketches |
| 0x0401–0x0403 | Foreign payloads |
| 0x0501–0x0503 | Partition index, sketch cube, catalog metadata |
| 0xF000–0xFFFF | Private and experimental use |

All other values are reserved.

## Metadata

Metadata is canonical JSON per RFC 8785 (keys sorted by UTF-16 code units,
ECMAScript number formatting, minimal escaping), with these additional rules:

- Integers with an absolute value above 2^53−1 are written as decimal strings.
- Non-finite numbers are not allowed.
- Duplicate keys make the file invalid.
- Readers reject metadata that is not byte-identical to its canonical form.
- Strings are stored exactly as given, without Unicode normalisation.
  Producers should emit NFC.
- Timestamps are RFC 3339 strings in UTC with a `Z` suffix. The 0.1 producer
  writes no timestamps, so builds are reproducible.
- Required top-level fields: `format_version`, `producer`, `source`,
  `profiles`, `sketch_descriptors`, `reference_identifiers`, `provenance`,
  `statistics`, `required_features` and `extensions`.
- A missing required field makes the file invalid. `spec/metadata.schema.json`
  is the machine-readable schema of the metadata.
- `statistics.exact` is either an object of exact counts or `null` when the
  counts are unknown (imported or derived sets, ADR-0012).
- An unknown entry in `required_features` makes the file unreadable.
- Unknown keys elsewhere, and everything under `extensions`, are ignored by
  readers.

`sketch_descriptors[i]` maps block `block_index` to its complete algorithm
description: algorithm, wire version, parameters, profile index, hash
(algorithm, seed, domain) and default estimator.

## Payload schemas (wire version 1)

- **ExaLogLog (0x0101):** `u16 wire=1 | u8 t | u8 d | u8 p | u8 representation`.
  - Representation 0: packed registers, `ceil(2^p·(6+t+d)/8)` bytes, register
    i at bit offset `i·(6+t+d)`, least-significant bit first. Padding bits are 0.
  - Representation 1: `u32 count | count × u32 hash tokens`, strictly increasing.
- **HyperLogLog (0x0103):** `u16 wire=1 | u8 p | 6-bit packed registers`, laid out as above.
- **UltraLogLog (0x0104):** `u16 wire=1 | u8 p | 2^p one-byte registers` (hash4j state layout).
- **FracMinHash (0x0202):** `u16 wire=1 | u8 flags (bit 0 abundance) | u64 scaled | u64 count | count × u64 hashes, strictly increasing, each ≤ max_hash(scaled) | [count × u64 abundances ≥ 1]`.
- **Theta (0x0205):** `u16 wire=1 | u8 lg_k | u64 theta | u64 count | count × u64 63-bit values, strictly increasing, in 1..theta`.
- **HyperLogLog++ (0x0105):** `u16 wire=1 | u8 p | u8 sp | u8 representation`; 0 = sparse: `u32 n | n × u32 flushed values (sorted, deduplicated) | u32 m | m × u32 buffered values (sorted)`; 1 = normal: `2^p` one-byte registers. Encoded sparse values follow zetasketch.
- **Count-Min (0x0302):** `u16 wire=1 | u8 hashes | u32 buckets | u64 seed | u64 total | hashes × buckets × u64 counters` (row-major). Valid parameters: `1 ≤ hashes ≤ 127`, `buckets ≥ 3`, `hashes × buckets < 2^30`; every row sums to `total`.
- **ProbMinHash (0x0207):** `u16 wire=1 | u32 m | u64 distinct | u64 total_weight | m × u64 element hashes` (all zero when `distinct = 0`). Valid: `1 ≤ m ≤ 2^16`, `total_weight ≥ distinct`. Not mergeable.
- **SpaceSaving (0x0303):** `u16 wire=1 | u32 capacity | u64 total | u32 n | n × (u64 item, u64 count, u64 error)` in ascending count, ties in arrival order. Valid: `1 ≤ capacity ≤ 2^24`, `n ≤ capacity`, `1 ≤ count`, `error ≤ count`, distinct items, `Σ (count − error) ≤ total`.
- **SetSketch1 (0x0203) / SetSketch2 (0x0204):** `u16 wire=1 | u32 m | f64 b | f64 a | u16 q | m × u16 registers ≤ q+1`. Valid parameters: `1 ≤ m ≤ 2^20`, `1.001 ≤ b ≤ 2`, `a > 0`, `q ≤ 65534`.
- **Bottom-k (0x0201):** `u16 wire=1 | u8 flags (bit 0 abundance) | u32 k | u64 count ≤ k | count × u64 hashes, strictly increasing | [count × u64 abundances ≥ 1]`.
- **Exact small set (0x0002):** `u16 wire=1 | u8 flags (bit 0 overflowed) | u32 capacity | u64 count | count × u64 hashes`, strictly increasing.

Decoders reject trailing bytes, out-of-range parameters, invalid register
states and counts that exceed the payload length.

## Integrity domains

| Domain | Mechanism |
|---|---|
| Container integrity | CRC32C per structure; SHA-256 footer |
| Source byte integrity | `source.sha256` and `source.byte_length` of the raw input bytes |
| Logical content digest | `source.logical_digest` (null in 0.1) |
| Semantic sketch identity | Profile descriptor + hash domain + sketch parameters; independent of codec |
| Cryptographic authenticity | Not provided: a checksum without a trusted expected digest proves nothing about origin |
