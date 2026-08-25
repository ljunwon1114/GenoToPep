from genotopep.core import FastaRecord, peptide_id, read_fasta
from genotopep.generation import (
    cleavage_boundaries,
    generate_cleavage,
    generate_intact,
    generate_windows,
)


def test_read_fasta_and_stable_exact_sequence_identity(tmp_path):
    fasta = tmp_path / "input.faa"
    fasta.write_text(">p1 description\nMKKL\nAV\n>p2\nGGG\n", encoding="utf-8")

    records = list(read_fasta(fasta))

    assert records == [
        FastaRecord(id="p1", description="p1 description", sequence="MKKLAV"),
        FastaRecord(id="p2", description="p2", sequence="GGG"),
    ]
    assert peptide_id("MKKLAV").startswith("sha256:")
    assert peptide_id("MKKLAV") == peptide_id("MKKLAV")
    assert peptide_id("MKKLAV") != peptide_id("mkkLav")


def test_intact_includes_both_length_boundaries():
    emitted = list(generate_intact("ABCDEFGHIJ", min_length=3, max_length=10))

    assert [(x.sequence, x.start, x.end, x.strategy) for x in emitted] == [
        ("ABCDEFGHIJ", 1, 10, "intact")
    ]
    assert list(generate_intact("AB", min_length=3, max_length=10)) == []
    assert list(generate_intact("ABCDEFGHIJK", min_length=3, max_length=10)) == []


def test_windows_enumerates_inclusive_lengths_with_stride():
    emitted = list(generate_windows("ABCDE", min_length=2, max_length=3, stride=2))

    assert [(x.sequence, x.start, x.end, x.window_length) for x in emitted] == [
        ("AB", 1, 2, 2),
        ("CD", 3, 4, 2),
        ("ABC", 1, 3, 3),
        ("CDE", 3, 5, 3),
    ]


def test_versioned_cleavage_rules_create_expected_boundary_union():
    sequence = "AKPRAFWMPYPN"

    assert cleavage_boundaries(sequence, ("trypsin",)) == (0, 4, len(sequence))
    assert cleavage_boundaries(sequence, ("chymotrypsin",)) == (0, 6, len(sequence))
    assert cleavage_boundaries(sequence, ("cnbr",)) == (0, 8, len(sequence))
    assert cleavage_boundaries(sequence, ("all",)) == (0, 4, 6, 8, len(sequence))


def test_cleavage_enumerates_all_adjacent_boundary_joinings():
    emitted = list(
        generate_cleavage("AKRF", min_length=1, max_length=4, modes=("trypsin",))
    )

    assert [x.sequence for x in emitted] == ["AK", "AKR", "AKRF", "R", "RF", "F"]
    assert [(x.start, x.end) for x in emitted] == [
        (1, 2),
        (1, 3),
        (1, 4),
        (3, 3),
        (3, 4),
        (4, 4),
    ]
    assert [x.internal_boundaries_joined for x in emitted] == [0, 1, 2, 0, 1, 0]
