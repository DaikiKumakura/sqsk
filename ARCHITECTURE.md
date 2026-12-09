# Architecture

```text
sqsk-cli ──> sqsk-core ──> sqsk-format (container, canonical JSON, codecs)
                 │──> sqsk-io (transport, compression detection, source digest)
                 │──> sqsk-fastx (FASTA/FASTQ)  ──> sqsk-profile (semantic profiles)
                 │──> sqsk-hash (hash registry)
                 └──> sketches: sqsk-exaloglog, sqsk-hyperloglog, sqsk-exact
                                 └──> sqsk-types (Estimate, errors, capability traits)
```

Each layer is kept separate:

- Source decoding (io, fastx) is separate from biological semantics (profile).
- Semantics is separate from hashing (hash).
- Hashing is separate from the sketch algorithms.
- The algorithms are separate from serialization: payload codecs in
  sqsk-core, the container in sqsk-format.
- Statistical outputs carry estimator identity, status and uncertainty (sqsk-types).

Crates from the specification's layout are added when they are implemented
(ADR-0004). sqsk-hyperloglog reuses the ExaLogLog likelihood solver, because
HyperLogLog is ExaLogLog with t = 0 and d = 0.
