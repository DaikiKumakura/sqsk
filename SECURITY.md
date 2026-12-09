# Security

## Reporting
Please report vulnerabilities privately through GitHub security advisories on
the repository rather than public issues.

## Threat model (0.1)
- `.sqsk` files and biological inputs are untrusted. Readers validate every
  length and offset before allocating, enforce limits on metadata size, block
  count and decompressed size, and reject malformed structures. Parsers are
  tested on random inputs to make sure they never panic.
- Checksums (CRC32C, SHA-256) detect accidental corruption. They do not prove
  who produced a file, and SQSK does not sign files.
- Hashing does not anonymise biological data. Sketches can reveal membership
  of specific sequences. Use keyed hash domains (HMAC-SHA-256, available in
  the hash registry) and access control for sensitive data.
- The producer records no absolute paths, user names or timestamps by default.
  `--record-file-name` adds only the base file name.
