# SQSK — agent instructions

SQSK (Sequence Sketch) is a Rust workspace producing persistent, mergeable probabilistic sketches of biological datasets.

## Before working
1. Read `DECISIONS.md`, `IMPLEMENTATION_STATUS.md` and the local-only `docs/progress.md` (not in Git).
2. The full specification is the local-only `MEMO.md` (not in Git). It defines the 1.0 scope.

## Environment
- Conda environment `sqsk` (miniforge). Rust lives inside it: set `RUSTUP_HOME=<env>\rustup` and `CARGO_HOME=<env>\cargo` (stored as conda env vars) and put `<env>\cargo\bin` on PATH.
- Host toolchain: `stable-x86_64-pc-windows-gnu`, pinned by `rust-toolchain.toml`.
- Python reference tools (mmh3, xxhash, sourmash) are installed in the same environment.

## Rules
- No placeholders, `todo!()`, `unimplemented!()` or stub commands. A feature is either implemented and tested or absent and listed as unimplemented.
- Parity fixtures come from external reference implementations with recorded provenance (ADR-0005).
- Do not mark a requirement verified without evidence in `requirements.yaml`.
- Commits are authored by the owner only; no AI co-author lines.
- Before 0.1 the GitHub repository is private. Do not publish, push, release or archive without the owner's instruction.
- Keep local paths, user names and internal notes out of committed files.

## Checks
`cargo fmt --all -- --check && cargo clippy --workspace --all-targets -- -D warnings && cargo test --workspace`
