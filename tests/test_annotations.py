import pytest

from genotopep.annotations import (
    map_peptide_to_genome,
    parse_gff3,
    resolve_protein_feature,
)


def test_gff3_links_protein_and_maps_plus_and_minus_coordinates(tmp_path):
    gff = tmp_path / "annotation.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "ctg1\tcaller\tCDS\t10\t42\t.\t+\t0\tID=gene1;protein_id=p1\n"
        "ctg1\tcaller\tCDS\t100\t132\t.\t-\t0\tID=gene2;protein_id=p2\n",
        encoding="utf-8",
    )

    features = parse_gff3(gff)
    plus = resolve_protein_feature("p1", features)
    minus = resolve_protein_feature("p2", features)

    assert map_peptide_to_genome(plus, 2, 3) == (13, 18)
    assert map_peptide_to_genome(minus, 2, 3) == (124, 129)


def test_gff3_missing_or_ambiguous_mapping_is_an_error(tmp_path):
    gff = tmp_path / "annotation.gff3"
    gff.write_text(
        "ctg1\tx\tCDS\t1\t33\t.\t+\t0\tID=a;protein_id=dup\n"
        "ctg1\tx\tCDS\t40\t72\t.\t+\t0\tID=b;protein_id=dup\n",
        encoding="utf-8",
    )
    features = parse_gff3(gff)

    with pytest.raises(ValueError, match="ambiguous"):
        resolve_protein_feature("dup", features)
    with pytest.raises(KeyError, match="missing"):
        resolve_protein_feature("missing", features)
