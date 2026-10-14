from genotopep.orfs import call_orfs, minimum_gene_nt


def test_ten_residue_complete_orf_requires_33_nt():
    assert minimum_gene_nt(10) == 33


def test_contig_without_predicted_genes_returns_empty_records():
    assert call_orfs("short_contig", "ACGTACGT", min_protein_aa=10) == []


def test_pyrodigal_returns_stop_free_protein_and_coordinates():
    coding = "ATG" + "GCTGACAAAGTTCCGGAT" * 20 + "TAA"
    sequence = "A" * 60 + "AGGAGGAAAAAA" + coding + "A" * 60

    genes = call_orfs("contig_1", sequence, min_protein_aa=10)

    assert genes
    gene = max(genes, key=lambda item: len(item.protein_sequence))
    assert gene.contig_id == "contig_1"
    assert gene.caller == "pyrodigal"
    assert gene.min_gene_nt == 33
    assert "*" not in gene.protein_sequence
    assert len(gene.nucleotide_sequence) == len(gene.protein_sequence) * 3 + 3
    assert 1 <= gene.start <= gene.end <= len(sequence)
    assert gene.strand in {"+", "-"}
