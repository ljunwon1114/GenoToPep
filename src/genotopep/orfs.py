from __future__ import annotations

from dataclasses import dataclass

import pyrodigal


def minimum_gene_nt(min_protein_aa: int) -> int:
    if min_protein_aa < 1:
        raise ValueError("min_protein_aa must be >= 1")
    return min_protein_aa * 3 + 3


@dataclass(frozen=True)
class OrfRecord:
    id: str
    contig_id: str
    start: int
    end: int
    strand: str
    frame: int
    protein_sequence: str
    nucleotide_sequence: str
    start_type: str
    partial_begin: bool
    partial_end: bool
    translation_table: int
    caller: str
    caller_version: str
    min_gene_nt: int


def build_gene_finder(min_protein_aa: int = 10) -> pyrodigal.GeneFinder:
    min_gene = minimum_gene_nt(min_protein_aa)
    return pyrodigal.GeneFinder(
        meta=True,
        closed=False,
        min_gene=min_gene,
        min_edge_gene=min_gene,
        max_overlap=0,
    )


def call_orfs(
    contig_id: str,
    sequence: str,
    *,
    min_protein_aa: int = 10,
    finder: pyrodigal.GeneFinder | None = None,
) -> list[OrfRecord]:
    min_gene = minimum_gene_nt(min_protein_aa)
    finder = finder or build_gene_finder(min_protein_aa)
    genes = finder.find_genes(sequence)
    if len(genes) == 0:
        return []
    translation_table = genes.training_info.translation_table
    records: list[OrfRecord] = []
    for index, gene in enumerate(genes, start=1):
        strand = "+" if gene.strand == 1 else "-"
        if gene.strand == 1:
            frame = ((gene.begin - 1) % 3) + 1
        else:
            frame = -(((len(sequence) - gene.end) % 3) + 1)
        records.append(
            OrfRecord(
                id=f"{contig_id}_orf_{index}",
                contig_id=contig_id,
                start=gene.begin,
                end=gene.end,
                strand=strand,
                frame=frame,
                protein_sequence=gene.translate(include_stop=False),
                nucleotide_sequence=gene.sequence(),
                start_type=gene.start_type,
                partial_begin=bool(gene.partial_begin),
                partial_end=bool(gene.partial_end),
                translation_table=translation_table,
                caller="pyrodigal",
                caller_version=pyrodigal.__version__,
                min_gene_nt=min_gene,
            )
        )
    return records
