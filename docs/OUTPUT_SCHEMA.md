# GenoToPep output schema

This document defines the tabular output contracts written by GenoToPep. All integer coordinates are inclusive and 1-based unless stated otherwise.

Empty values are serialized as zero-length TSV fields, not as `None` or `null`. They indicate that a field is not applicable to the selected strategy or input route, or that genomic mapping is unavailable; they should not be interpreted as an accidentally missing value. Readers such as pandas commonly convert both cases to `NaN`, so retain the discriminator columns named below when interpreting empty fields.

### Occurrence TSV columns

Interpret `coordinate_scope` before reading the table. It distinguishes the coordinate contracts:

- `protein_and_genomic`: genomic mapping is available from an FNA-called ORF or a successful FAA+GFF3 mapping, so columns 13–18 are populated.
- `protein_only`: genomic mapping is unavailable, so columns 13–18 are all empty; protein-relative columns 10–11 remain available.

Also retain `generation_strategy` and `source_input_type` when reading conditional columns:

- Columns 19–20 are populated only for `windows`; otherwise they are not applicable.
- Columns 21–23 are populated only for `cleavage`; otherwise they are not applicable.
- Columns 24–26 are populated only for FNA input; they are not applicable to supplied FAA input.

| # | Column | Type | Definition and empty-value meaning |
|---:|---|---|---|
| 1 | `peptide_id` | string | `sha256:<digest>` of the exact normalized peptide sequence |
| 2 | `peptide_sequence` | string | Exact candidate amino-acid sequence |
| 3 | `peptide_length` | integer | Candidate length in amino acids |
| 4 | `generation_strategy` | enum | `intact`, `windows`, or `cleavage`; interpret strategy-specific fields using this value |
| 5 | `source_input_type` | enum | `faa` or `fna`; interpret input-specific fields using this value |
| 6 | `source_gene_id` | string | Supplied protein or called-ORF identifier |
| 7 | `parent_protein_id` | string | Parent protein identifier; currently equal to `source_gene_id` |
| 8 | `original_protein_header` | string | Original FAA header, or called-ORF identifier for FNA input |
| 9 | `protein_length` | integer | Normalized parent-protein length in amino acids |
| 10 | `peptide_start_aa_1based` | integer | Peptide start in the parent protein |
| 11 | `peptide_end_aa_1based` | integer | Peptide end in the parent protein |
| 12 | `coordinate_scope` | enum | Interpret before columns 13–18: `protein_and_genomic` or `protein_only` |
| 13 | `parent_contig` | string or empty | Parent contig; empty when `coordinate_scope=protein_only` |
| 14 | `gene_start_nt_1based` | integer or empty | CDS/ORF genomic start; empty when `coordinate_scope=protein_only` |
| 15 | `gene_end_nt_1based` | integer or empty | CDS/ORF genomic end; empty when `coordinate_scope=protein_only` |
| 16 | `gene_strand` | enum or empty | `+` or `-`; empty when `coordinate_scope=protein_only` |
| 17 | `peptide_start_nt_1based` | integer or empty | Peptide genomic start; empty when `coordinate_scope=protein_only` |
| 18 | `peptide_end_nt_1based` | integer or empty | Peptide genomic end; empty when `coordinate_scope=protein_only` |
| 19 | `window_length` | integer or empty | Window length for `windows`; not applicable and empty otherwise |
| 20 | `window_stride` | integer or empty | Window stride for `windows`; not applicable and empty otherwise |
| 21 | `cleavage_modes` | comma-separated string or empty | Resolved modes for `cleavage`; not applicable and empty otherwise |
| 22 | `elementary_fragment_count` | integer or empty | Adjacent elementary fragments joined for `cleavage`; not applicable and empty otherwise |
| 23 | `internal_boundaries_joined` | integer or empty | Internal cleavage boundaries crossed for `cleavage`; not applicable and empty otherwise |
| 24 | `orf_caller` | string or empty | ORF caller for FNA input; not applicable and empty for FAA input |
| 25 | `orf_caller_version` | string or empty | ORF-caller version for FNA input; not applicable and empty for FAA input |
| 26 | `min_gene_nt` | integer or empty | Minimum gene length used for FNA ORF calling; not applicable and empty for FAA input |

### Exclusion TSV columns

Noncanonical exclusions are aggregated to one row per source protein, strategy, and reason. `counts.exclusions` is the exact number of excluded candidate occurrences; `counts.exclusion_groups` is the number of aggregate rows written. The table has no `peptide_id` because excluded candidates are not retained as peptide records.

| # | Column | Type | Definition and empty-value meaning |
|---:|---|---|---|
| 1 | `source_input_type` | enum | `faa` or `fna` |
| 2 | `source_gene_id` | string | Supplied protein or called-ORF identifier |
| 3 | `parent_protein_id` | string | Parent protein identifier |
| 4 | `original_protein_header` | string | Original FAA header or called-ORF identifier |
| 5 | `protein_length` | integer | Normalized parent-protein length in amino acids |
| 6 | `generation_strategy` | enum | Strategy whose candidates were excluded |
| 7 | `reason` | enum | Exclusion reason; currently `noncanonical_amino_acid` |
| 8 | `excluded_occurrences` | integer | Exact number of excluded candidate occurrences represented by the aggregate row |
| 9 | `noncanonical_positions_aa_1based` | comma-separated integers | Noncanonical residue positions in the parent protein |
| 10 | `noncanonical_residues` | comma-separated string | Residues corresponding to the reported positions |

Only the canonical 20 amino acids are admitted to peptide FASTA output. Candidates containing other symbols contribute to the aggregate exclusion table.

### ORF TSV columns

`*.orfs.tsv.gz` is written only for FNA input. Its rows are self-contained: `protein_sequence` and `nucleotide_sequence` intentionally duplicate the records in `*.orfs.faa.gz` and `*.orfs.fna.gz`. All 15 fields are populated for every emitted ORF row.

| # | Column | Type | Definition and empty-value meaning |
|---:|---|---|---|
| 1 | `id` | string | Unique called-ORF identifier |
| 2 | `contig_id` | string | Parent assembly-contig identifier |
| 3 | `start` | integer | ORF genomic start, inclusive and 1-based |
| 4 | `end` | integer | ORF genomic end, inclusive and 1-based |
| 5 | `strand` | enum | `+` or `-` |
| 6 | `frame` | integer | Signed reading frame (`1` to `3` or `-1` to `-3`) |
| 7 | `protein_sequence` | string | Uppercase translated protein sequence without a terminal stop symbol |
| 8 | `nucleotide_sequence` | string | ORF nucleotide sequence returned by Pyrodigal |
| 9 | `start_type` | string | Pyrodigal start-site classification |
| 10 | `partial_begin` | boolean | `True` when the ORF begins partially at a contig edge; otherwise `False` |
| 11 | `partial_end` | boolean | `True` when the ORF ends partially at a contig edge; otherwise `False` |
| 12 | `translation_table` | integer | Genetic-code table used by Pyrodigal |
| 13 | `caller` | string | ORF caller; currently `pyrodigal` |
| 14 | `caller_version` | string | Pyrodigal version used for the run |
| 15 | `min_gene_nt` | integer | Minimum gene length configured for ORF calling |
