# Changelog

All notable user-visible changes to GenoToPep are documented here.

## [Unreleased]

## [0.2.0.2] - 2026-10-14

### Fixed

- Return an empty ORF result for contigs on which Pyrodigal predicts no genes, instead of attempting to read unavailable training metadata.

### Validation

- Added a regression test for short contigs without predicted genes.

## [0.2.0.1] - 2026-08-25

### Documentation

- Reorganized the README around version-independent installation, a concise executable Quickstart, output relationships, and a consolidated reproducibility section.
- Moved the 26-column occurrence and 10-column exclusion contracts to `docs/OUTPUT_SCHEMA.md` and added the complete 15-column ORF TSV contract.
- Documented coordinate-scope, input-route, strategy-specific, and dataframe null-value semantics before the conditional output columns.
- Added live PyPI, Bioconda, license, and CI badges.

### Validation

- Expanded release-document contract tests to fix the README section order, Quickstart warning placement, version-independent installation, and exact output-schema structure.

## [0.2.0] - 2026-08-25

### Added

- Added `genotopep estimate` for exact occurrence-level workload counting without peptide output generation. The default strategy selection is `all` (`intact`, `windows`, and `cleavage`).
- Added non-blocking warnings for strategies with at least 10,000,000 candidate events.
- Added role-specific scientific-payload SHA-256 values and a combined deterministically framed `payload_sha256`.
- Added public source tests and expanded CI configuration for Python 3.10-3.14, Linux, macOS, and Windows.
- Added an exclusive sibling generation lock for concurrent GenoToPep invocations targeting the same output directory.

### Changed

- Migrated manifest schema 1 to manifest schema 2. GenoToPep 0.2.0 cannot resume 0.1.x or schema-1 output directories; regenerate the output under 0.2.0 instead.
- Changed unique peptide FASTA serialization from first-occurrence order to binary lexicographic exact-sequence order. File checksums therefore change even when the peptide set is unchanged.
- Changed exclusion TSV output from one row per excluded candidate to aggregate rows by source protein, strategy, and reason. Manifest `counts.exclusions` remains the exact excluded occurrence count; `counts.exclusion_groups` reports written rows.
- Changed deterministic scientific-payload compression from the Python gzip default to explicit gzip `compresslevel 6`, empty embedded filename, and `mtime 0`. Decompressed scientific content is unchanged, but compressed bytes and their checksums differ from level-9 output.
- Recorded uppercase case normalization and compression settings in `run-config.yaml` and resume validation.
- Improved SQLite exact-sequence deduplication and positional TSV serialization for large candidate universes.

### Validation

- Duplicate FASTA record identifiers are rejected because they make occurrence provenance ambiguous.
- FASTA headers containing tabs, DEL, or other control characters are rejected.
- Failed or interrupted runs close SQLite and remove only their own incomplete directory.
- Resume uses input and optional GFF3 content hashes rather than input-path identity, while still requiring matching scientific parameters, schema/code identity, payloads, and checksums.

### Compatibility notes

- Candidate generation remains exhaustive: there is no cap, sampling, or approximate deduplication.
- Self-authored checksums detect accidental corruption and internal inconsistency; they are not authentication against deliberate replacement of the complete output inventory.

[Unreleased]: https://github.com/ljunwon1114/GenoToPep/compare/v0.2.0.2...HEAD
[0.2.0.2]: https://github.com/ljunwon1114/GenoToPep/compare/v0.2.0.1...v0.2.0.2
[0.2.0.1]: https://github.com/ljunwon1114/GenoToPep/compare/v0.2.0...v0.2.0.1
[0.2.0]: https://github.com/ljunwon1114/GenoToPep/compare/v0.1.0.1...v0.2.0
