import csv
import gzip
import hashlib
import json
import sqlite3
from pathlib import Path

import pytest
import yaml

from genotopep import pipeline
from genotopep.cli import main
from genotopep.pipeline import run_estimate

_TEST_CODONS = {
    "ATG": "M",
    "GCT": "A",
    "GAC": "D",
    "AAA": "K",
    "GTT": "V",
    "CCG": "P",
}


def _reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _translate_test_codons(sequence: str) -> str:
    assert len(sequence) % 3 == 0
    return "".join(
        _TEST_CODONS[sequence[index : index + 3]]
        for index in range(0, len(sequence), 3)
    )


def _sha256_gzip_decoded(path: Path) -> str:
    digest = hashlib.sha256()
    with gzip.open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def test_faa_intact_cli_writes_unique_faa_metadata_and_run_records(tmp_path):
    proteins = tmp_path / "sample.proteins.faa"
    proteins.write_text(
        ">p1 first protein\nMKKLAV\n>p2 duplicate sequence\nMKKLAV\n",
        encoding="utf-8",
    )
    output = tmp_path / "result"

    exit_code = main(
        [
            "generate",
            "intact",
            "--proteins",
            str(proteins),
            "--min-length",
            "3",
            "--max-length",
            "10",
            "--output",
            str(output),
        ]
    )

    assert exit_code == 0
    prefix = "sample.proteins"
    faa = output / f"{prefix}.intact.peptides.faa.gz"
    tsv = output / f"{prefix}.intact.peptide_occurrences.tsv.gz"
    with gzip.open(faa, "rt", encoding="utf-8") as handle:
        text = handle.read()
    assert text.count(">sha256:") == 1
    assert "MKKLAV" in text
    with gzip.open(tsv, "rt", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == 2
    assert {row["parent_protein_id"] for row in rows} == {"p1", "p2"}
    assert {row["coordinate_scope"] for row in rows} == {"protein_only"}
    assert {row["peptide_sequence"] for row in rows} == {"MKKLAV"}

    config = yaml.safe_load((output / f"{prefix}.run-config.yaml").read_text())
    manifest = json.loads((output / f"{prefix}.manifest.json").read_text())
    assert config["strategy"]["name"] == "intact"
    assert config["input"]["sha256"]
    assert config["input"]["size_bytes"] == len(proteins.read_bytes())
    assert config["input"]["audit"] == {"record_count": 2, "total_symbols": 12}
    assert config["normalization"] == {
        "terminal_stop": "remove",
        "allowed_alphabet": "canonical_20",
        "case": "upper",
        "peptide_identity": "sha256_exact_sequence",
    }
    assert config["compression"] == {
        "format": "gzip",
        "compresslevel": 6,
        "embedded_filename": "",
        "mtime": 0,
    }
    assert config["runtime"]["python"]
    assert set(config["code_identity"]) == {
        "annotations.py", "cli.py", "core.py", "generation.py", "orfs.py", "pipeline.py"
    }
    assert manifest["status"] == "complete"
    assert manifest["counts"] == {
        "unique_peptides": 1,
        "occurrences": 2,
        "exclusions": 0,
        "exclusion_groups": 0,
    }
    assert (output / f"{prefix}.command.txt").is_file()
    assert (output / f"{prefix}.run.log").is_file()
    assert (output / f"{prefix}.checksums.sha256").is_file()
    assert not (tmp_path / ".result.genotopep.lock").exists()


def test_case_and_terminal_stop_normalization_match_estimate_and_generation(tmp_path):
    proteins = tmp_path / "normalized.faa"
    proteins.write_text(">mixed\nmKkLav**\n", encoding="utf-8")
    estimate = run_estimate(
        strategies=("intact",),
        proteins=proteins,
        assembly=None,
        gff=None,
        min_length=6,
        max_length=6,
        stride=1,
        cleavage_modes=("all",),
        min_orf_aa=10,
    )
    assert estimate["strategies"]["intact"] == {
        "occurrences": 1,
        "exclusions": 0,
    }
    output = tmp_path / "normalized-output"
    assert main([
        "generate", "intact", "--proteins", str(proteins),
        "--min-length", "6", "--max-length", "6", "--output", str(output),
    ]) == 0
    with gzip.open(
        output / "normalized.intact.peptides.faa.gz", "rt", encoding="utf-8"
    ) as handle:
        sequences = [line.strip() for line in handle if not line.startswith(">")]
    assert sequences == ["MKKLAV"]


def test_estimate_help_defines_occurrence_upper_bound_and_exclusion_unit(capsys):
    with pytest.raises(SystemExit) as error:
        main(["estimate", "--help"])

    assert error.value.code == 0
    help_text = " ".join(capsys.readouterr().out.lower().split())
    assert "occurrence" in help_text
    assert "including duplicate sequences" in help_text
    assert "upper bound" in help_text
    assert "unique peptide" in help_text
    assert "exclusion counts are occurrence-level" in help_text


def test_exclusions_are_aggregated_per_source_and_reason(tmp_path):
    proteins = tmp_path / "noncanonical.faa"
    proteins.write_text(">p1\nAAAAAAAAAAXAAAAAAAAAA\n", encoding="utf-8")
    output = tmp_path / "noncanonical-output"

    assert main([
        "generate", "windows", "--proteins", str(proteins),
        "--min-length", "5", "--max-length", "15", "--stride", "1",
        "--output", str(output),
    ]) == 0

    with gzip.open(
        output / "noncanonical.windows.exclusions.tsv.gz",
        "rt",
        encoding="utf-8",
        newline="",
    ) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    manifest = json.loads(
        (output / "noncanonical.manifest.json").read_text(encoding="utf-8")
    )

    assert len(rows) == 1
    assert rows[0]["source_gene_id"] == "p1"
    assert rows[0]["reason"] == "noncanonical_amino_acid"
    assert rows[0]["excluded_occurrences"] == "90"
    assert rows[0]["noncanonical_positions_aa_1based"] == "11"
    assert rows[0]["noncanonical_residues"] == "X"
    assert "sequence" not in rows[0]
    assert manifest["counts"]["occurrences"] == 42
    assert manifest["counts"]["exclusions"] == 90
    assert manifest["counts"]["exclusion_groups"] == 1


def test_sequence_database_uses_sequence_only_primary_key_without_rowid():
    database = sqlite3.connect(":memory:")
    try:
        pipeline._initialize_sequence_database(database)
        columns = database.execute("PRAGMA table_info(peptides)").fetchall()
        sql = database.execute(
            "SELECT sql FROM sqlite_master WHERE type = 'table' AND name = 'peptides'"
        ).fetchone()[0]
    finally:
        database.close()

    assert [column[1] for column in columns] == ["sequence"]
    assert columns[0][5] == 1
    assert "WITHOUT ROWID" in sql.upper()
    assert "NOT NULL" in sql.upper()


def test_faa_generation_hot_path_does_not_use_dict_writer(tmp_path, monkeypatch):
    proteins = tmp_path / "writer.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")

    class ForbiddenDictWriter:
        def __init__(self, *args, **kwargs):
            raise AssertionError("csv.DictWriter used in FAA generation hot path")

    monkeypatch.setattr(pipeline.csv, "DictWriter", ForbiddenDictWriter)

    assert main([
        "generate", "windows", "--proteins", str(proteins),
        "--min-length", "3", "--max-length", "4", "--stride", "1",
        "--output", str(tmp_path / "writer-output"),
    ]) == 0


def test_positional_tsv_rows_preserve_printable_headers_and_column_count(tmp_path):
    proteins = tmp_path / "printable.faa"
    proteins.write_text('>p1 "quoted" Ω header\nMKKLAV\n', encoding="utf-8")
    output = tmp_path / "printable-output"

    assert main([
        "generate", "windows", "--proteins", str(proteins),
        "--min-length", "3", "--max-length", "4", "--stride", "1",
        "--output", str(output),
    ]) == 0

    with gzip.open(
        output / "printable.windows.peptide_occurrences.tsv.gz",
        "rt",
        encoding="utf-8",
        newline="",
    ) as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    assert all(len(row) == len(rows[0]) == len(pipeline.OCCURRENCE_FIELDS) for row in rows)
    assert {row[7] for row in rows[1:]} == {'p1 "quoted" Ω header'}


def test_unique_fasta_is_sorted_by_exact_sequence(tmp_path):
    proteins = tmp_path / "order.faa"
    proteins.write_text(">first\nVVV\n>second\nAAA\n", encoding="utf-8")
    output = tmp_path / "order-output"

    assert main([
        "generate", "intact", "--proteins", str(proteins),
        "--min-length", "3", "--max-length", "3", "--output", str(output),
    ]) == 0

    with gzip.open(
        output / "order.intact.peptides.faa.gz", "rt", encoding="utf-8"
    ) as handle:
        sequences = [line.strip() for line in handle if not line.startswith(">")]
    assert sequences == ["AAA", "VVV"]


def test_payload_sha256_is_stable_across_output_directories(tmp_path):
    proteins = tmp_path / "payload.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    manifests = []
    checksum_manifests = []
    decoded_payload_hashes = []

    for output_name in ("first-output", "second-output"):
        output = tmp_path / output_name
        assert main([
            "generate", "windows", "--proteins", str(proteins),
            "--min-length", "3", "--max-length", "4", "--stride", "1",
            "--output", str(output),
        ]) == 0
        manifests.append(
            json.loads((output / "payload.manifest.json").read_text(encoding="utf-8"))
        )
        checksum_manifests.append(
            (output / "payload.checksums.sha256").read_text(encoding="utf-8")
        )
        decoded_payload_hashes.append({
            path.name: _sha256_gzip_decoded(path)
            for path in output.glob("*.gz")
        })

    first, second = manifests
    assert first["schema_version"] == 2
    assert set(first["payload_files"]) == {
        "peptides_faa",
        "peptide_occurrences_tsv",
        "exclusions_tsv",
    }
    assert len(first["payload_sha256"]) == 64
    assert first["payload_sha256"] == second["payload_sha256"]
    assert first["payload_files"] == second["payload_files"]
    assert checksum_manifests[0] != checksum_manifests[1]
    expected_decoded_hashes = {
        "payload.windows.exclusions.tsv.gz": (
            "0da525147b2cad32331e3dc5da2fc5607d0d4ccd19135f9b8d101c88a34d548b"
        ),
        "payload.windows.peptide_occurrences.tsv.gz": (
            "aba022fe7560d53f4e4483578a81b43524bfdaeed05c960ad84c13ff2d4c526b"
        ),
        "payload.windows.peptides.faa.gz": (
            "2be479566f0ca9d61ab41e66398096c463d15c62d48f33e949de83f1b3ddf6d1"
        ),
    }
    assert decoded_payload_hashes == [expected_decoded_hashes, expected_decoded_hashes]


def test_faa_with_gff_adds_genomic_coordinates(tmp_path):
    proteins = tmp_path / "mapped.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    gff = tmp_path / "mapped.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "ctg1\tx\tCDS\t10\t30\t.\t+\t0\tID=gene1;protein_id=p1\n",
        encoding="utf-8",
    )
    output = tmp_path / "mapped-result"

    assert main([
        "generate", "intact", "--proteins", str(proteins), "--gff", str(gff),
        "--min-length", "3", "--max-length", "10", "--output", str(output),
    ]) == 0

    with gzip.open(output / "mapped.intact.peptide_occurrences.tsv.gz", "rt", encoding="utf-8", newline="") as handle:
        row = next(csv.DictReader(handle, delimiter="\t"))
    assert row["coordinate_scope"] == "protein_and_genomic"
    assert row["parent_contig"] == "ctg1"
    assert (row["peptide_start_nt_1based"], row["peptide_end_nt_1based"]) == ("10", "27")


def test_occurrence_coordinates_roundtrip_on_plus_and_minus_strands(tmp_path):
    coding = "ATGGCTGACAAAGTTCCG"
    contig = list("A" * 150)
    contig[9:27] = coding
    contig[99:117] = _reverse_complement(coding)
    contig_sequence = "".join(contig)
    proteins = tmp_path / "roundtrip.faa"
    proteins.write_text(">plus\nMADKVP\n>minus\nMADKVP\n", encoding="utf-8")
    gff = tmp_path / "roundtrip.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "ctg\ttest\tCDS\t10\t27\t.\t+\t0\tID=plus\n"
        "ctg\ttest\tCDS\t100\t117\t.\t-\t0\tID=minus\n",
        encoding="utf-8",
    )
    output = tmp_path / "roundtrip-output"

    assert main([
        "generate", "windows", "--proteins", str(proteins), "--gff", str(gff),
        "--min-length", "3", "--max-length", "3", "--stride", "1",
        "--output", str(output),
    ]) == 0

    with gzip.open(
        output / "roundtrip.windows.peptide_occurrences.tsv.gz",
        "rt",
        encoding="utf-8",
        newline="",
    ) as handle:
        rows = [
            row
            for row in csv.DictReader(handle, delimiter="\t")
            if row["peptide_sequence"] == "ADK"
        ]
    assert {row["parent_protein_id"] for row in rows} == {"plus", "minus"}
    for row in rows:
        start = int(row["peptide_start_nt_1based"])
        end = int(row["peptide_end_nt_1based"])
        nucleotide = contig_sequence[start - 1 : end]
        if row["gene_strand"] == "-":
            nucleotide = _reverse_complement(nucleotide)
        assert _translate_test_codons(nucleotide) == row["peptide_sequence"]


def test_partial_begin_orf_coordinates_roundtrip_from_contig(tmp_path):
    coding = "GACAAAGTTCCG" * 30
    contig_sequence = coding + "TAA" + "A" * 60
    assembly = tmp_path / "partial-begin.fna"
    assembly.write_text(f">edge\n{contig_sequence}\n", encoding="utf-8")
    output = tmp_path / "partial-begin-output"

    assert main([
        "generate", "intact", "--assembly", str(assembly),
        "--min-length", "10", "--max-length", "200", "--min-orf-aa", "10",
        "--output", str(output),
    ]) == 0

    with gzip.open(
        output / "partial-begin.orfs.tsv.gz", "rt", encoding="utf-8", newline=""
    ) as handle:
        orfs = list(csv.DictReader(handle, delimiter="\t"))
    assert len(orfs) == 1
    assert orfs[0]["partial_begin"] == "True"
    assert orfs[0]["partial_end"] == "False"

    with gzip.open(
        output / "partial-begin.intact.peptide_occurrences.tsv.gz",
        "rt",
        encoding="utf-8",
        newline="",
    ) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == 1
    row = rows[0]
    start = int(row["peptide_start_nt_1based"])
    end = int(row["peptide_end_nt_1based"])
    nucleotide = contig_sequence[start - 1 : end]
    assert _translate_test_codons(nucleotide) == row["peptide_sequence"]


def test_cleavage_cli_accepts_multiple_modes_and_records_resolved_modes(tmp_path):
    proteins = tmp_path / "cuts.faa"
    proteins.write_text(">p1\nAMKRF\n", encoding="utf-8")
    output = tmp_path / "cuts-result"

    assert main([
        "generate", "cleavage", "--proteins", str(proteins),
        "--cleavage-mode", "trypsin", "cnbr",
        "--min-length", "1", "--max-length", "5", "--output", str(output),
    ]) == 0

    config = yaml.safe_load((output / "cuts.run-config.yaml").read_text())
    assert config["strategy"]["cleavage_modes"] == ["trypsin", "cnbr"]
    with gzip.open(output / "cuts.cleavage.peptide_occurrences.tsv.gz", "rt", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert rows
    assert {row["cleavage_modes"] for row in rows} == {"trypsin,cnbr"}


def test_fna_cli_calls_pyrodigal_and_writes_orf_provenance(tmp_path):
    coding = "ATG" + "GCTGACAAAGTTCCGGAT" * 20 + "TAA"
    assembly = tmp_path / "marine.contigs.fna"
    assembly.write_text(
        ">contig_1\n" + "A" * 60 + "AGGAGGAAAAAA" + coding + "A" * 60 + "\n",
        encoding="utf-8",
    )
    output = tmp_path / "fna-result"

    assert main([
        "generate", "intact", "--assembly", str(assembly),
        "--min-length", "10", "--max-length", "200", "--output", str(output),
    ]) == 0

    assert (output / "marine.contigs.orfs.faa.gz").is_file()
    assert (output / "marine.contigs.orfs.gff3.gz").is_file()
    with gzip.open(output / "marine.contigs.intact.peptide_occurrences.tsv.gz", "rt", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert rows
    assert {row["orf_caller"] for row in rows} == {"pyrodigal"}
    assert {row["min_gene_nt"] for row in rows} == {"33"}
    config = yaml.safe_load((output / "marine.contigs.run-config.yaml").read_text())
    assert config["orf_calling"]["closed"] is False


def test_fna_estimate_matches_generation_manifests_for_all_strategies(
    tmp_path, capsys
):
    coding = "ATG" + "GCTGACAAAGTTCCGGAT" * 20 + "TAA"
    assembly = tmp_path / "estimate.contigs.fna"
    assembly.write_text(
        ">contig_1\n" + "A" * 60 + "AGGAGGAAAAAA" + coding + "A" * 60 + "\n",
        encoding="utf-8",
    )
    common = [
        "--assembly", str(assembly), "--min-length", "10", "--max-length", "50",
    ]

    assert main([
        "estimate", "all", *common, "--stride", "2",
        "--cleavage-mode", "trypsin", "cnbr",
    ]) == 0
    estimate = json.loads(capsys.readouterr().out)

    generation_options = {
        "intact": [],
        "windows": ["--stride", "2"],
        "cleavage": ["--cleavage-mode", "trypsin", "cnbr"],
    }
    for strategy, options in generation_options.items():
        output = tmp_path / f"fna-generated-{strategy}"
        assert main([
            "generate", strategy, *common, *options, "--output", str(output),
        ]) == 0
        manifest = json.loads(
            (output / "estimate.contigs.manifest.json").read_text(encoding="utf-8")
        )
        assert estimate["strategies"][strategy] == {
            "occurrences": manifest["counts"]["occurrences"],
            "exclusions": manifest["counts"]["exclusions"],
        }


def test_resume_accepts_only_verified_identical_complete_run(tmp_path):
    proteins = tmp_path / "resume.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    output = tmp_path / "resume-result"
    args = [
        "generate", "intact", "--proteins", str(proteins),
        "--min-length", "3", "--max-length", "10", "--output", str(output),
    ]
    assert main(args) == 0
    before = (output / "resume.manifest.json").read_bytes()

    assert main(args + ["--resume"]) == 0

    assert (output / "resume.manifest.json").read_bytes() == before


def test_resume_rejects_empty_checksum_manifest(tmp_path):
    proteins = tmp_path / "resume.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    output = tmp_path / "resume-result"
    args = [
        "generate", "intact", "--proteins", str(proteins),
        "--min-length", "3", "--max-length", "10", "--output", str(output),
    ]
    assert main(args) == 0
    (output / "resume.checksums.sha256").write_text("", encoding="utf-8")

    with pytest.raises(SystemExit) as error:
        main(args + ["--resume"])
    assert error.value.code == 2


def test_resume_rejects_different_input_type_for_same_path(tmp_path):
    sequence_file = tmp_path / "same.fasta"
    sequence_file.write_text(">record1\nATGAAATAA\n", encoding="utf-8")
    output = tmp_path / "resume-result"
    proteins_args = [
        "generate", "intact", "--proteins", str(sequence_file),
        "--min-length", "3", "--max-length", "10", "--output", str(output),
    ]
    assert main(proteins_args) == 0

    with pytest.raises(SystemExit) as error:
        main([
            "generate", "intact", "--assembly", str(sequence_file),
            "--min-length", "3", "--max-length", "10", "--output", str(output),
            "--resume",
        ])
    assert error.value.code == 2


def test_resume_rejects_different_semantic_code_identity(tmp_path):
    proteins = tmp_path / "resume.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    output = tmp_path / "resume-result"
    args = [
        "generate", "intact", "--proteins", str(proteins),
        "--min-length", "3", "--max-length", "10", "--output", str(output),
    ]
    assert main(args) == 0
    config_path = output / "resume.run-config.yaml"
    config = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    config["code_identity"]["pipeline.py"] = "0" * 64
    config_path.write_text(yaml.safe_dump(config, sort_keys=False), encoding="utf-8")
    config_hash = hashlib.sha256(config_path.read_bytes()).hexdigest()
    checksum_path = output / "resume.checksums.sha256"
    checksum_lines = checksum_path.read_text(encoding="utf-8").splitlines()
    checksum_path.write_text(
        "\n".join(
            f"{config_hash}  resume.run-config.yaml"
            if line.endswith("  resume.run-config.yaml") else line
            for line in checksum_lines
        ) + "\n",
        encoding="utf-8",
    )

    with pytest.raises(SystemExit) as error:
        main(args + ["--resume"])
    assert error.value.code == 2


def test_resume_rejects_checksum_path_traversal(tmp_path):
    proteins = tmp_path / "resume.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    output = tmp_path / "resume-result"
    args = [
        "generate", "intact", "--proteins", str(proteins),
        "--min-length", "3", "--max-length", "10", "--output", str(output),
    ]
    assert main(args) == 0
    outside = tmp_path / "outside.txt"
    outside.write_text("outside\n", encoding="utf-8")
    outside_hash = hashlib.sha256(outside.read_bytes()).hexdigest()
    checksum_path = output / "resume.checksums.sha256"
    with checksum_path.open("a", encoding="utf-8") as handle:
        handle.write(f"{outside_hash}  ../outside.txt\n")

    with pytest.raises(SystemExit) as error:
        main(args + ["--resume"])
    assert error.value.code == 2


def test_resume_rejects_missing_declared_output_and_checksum_entry(tmp_path):
    proteins = tmp_path / "resume.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    output = tmp_path / "resume-result"
    args = [
        "generate", "intact", "--proteins", str(proteins),
        "--min-length", "3", "--max-length", "10", "--output", str(output),
    ]
    assert main(args) == 0
    missing_name = "resume.intact.peptides.faa.gz"
    (output / missing_name).unlink()
    checksum_path = output / "resume.checksums.sha256"
    checksum_lines = checksum_path.read_text(encoding="utf-8").splitlines()
    checksum_path.write_text(
        "\n".join(line for line in checksum_lines if not line.endswith(f"  {missing_name}")) + "\n",
        encoding="utf-8",
    )

    with pytest.raises(SystemExit) as error:
        main(args + ["--resume"])
    assert error.value.code == 2


def test_resume_rejects_duplicate_checksum_filename(tmp_path):
    proteins = tmp_path / "resume.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    output = tmp_path / "resume-result"
    args = [
        "generate", "intact", "--proteins", str(proteins),
        "--min-length", "3", "--max-length", "10", "--output", str(output),
    ]
    assert main(args) == 0
    checksum_path = output / "resume.checksums.sha256"
    checksum_lines = checksum_path.read_text(encoding="utf-8").splitlines()
    checksum_path.write_text(
        "\n".join([*checksum_lines, checksum_lines[0]]) + "\n",
        encoding="utf-8",
    )

    with pytest.raises(SystemExit) as error:
        main(args + ["--resume"])
    assert error.value.code == 2


def test_resume_rejects_malformed_checksum_hash(tmp_path, capsys):
    proteins = tmp_path / "resume.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    output = tmp_path / "resume-result"
    args = [
        "generate", "intact", "--proteins", str(proteins),
        "--min-length", "3", "--max-length", "10", "--output", str(output),
    ]
    assert main(args) == 0
    checksum_path = output / "resume.checksums.sha256"
    checksum_lines = checksum_path.read_text(encoding="utf-8").splitlines()
    _, filename = checksum_lines[0].split(maxsplit=1)
    checksum_path.write_text(
        "\n".join([f"not-a-sha256  {filename.strip()}", *checksum_lines[1:]]) + "\n",
        encoding="utf-8",
    )

    with pytest.raises(SystemExit) as error:
        main(args + ["--resume"])
    assert error.value.code == 2
    assert "checksum hash is malformed" in capsys.readouterr().err


def test_resume_rejects_different_normalization_policy(tmp_path):
    proteins = tmp_path / "resume.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    output = tmp_path / "resume-result"
    args = [
        "generate", "intact", "--proteins", str(proteins),
        "--min-length", "3", "--max-length", "10", "--output", str(output),
    ]
    assert main(args) == 0
    config_path = output / "resume.run-config.yaml"
    config = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    config["normalization"]["terminal_stop"] = "keep"
    config_path.write_text(yaml.safe_dump(config, sort_keys=False), encoding="utf-8")
    config_hash = hashlib.sha256(config_path.read_bytes()).hexdigest()
    checksum_path = output / "resume.checksums.sha256"
    checksum_lines = checksum_path.read_text(encoding="utf-8").splitlines()
    checksum_path.write_text(
        "\n".join(
            f"{config_hash}  resume.run-config.yaml"
            if line.endswith("  resume.run-config.yaml") else line
            for line in checksum_lines
        ) + "\n",
        encoding="utf-8",
    )

    with pytest.raises(SystemExit) as error:
        main(args + ["--resume"])
    assert error.value.code == 2


def test_resume_rejects_malformed_run_config_structure(tmp_path):
    proteins = tmp_path / "resume.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    output = tmp_path / "resume-result"
    args = [
        "generate", "intact", "--proteins", str(proteins),
        "--min-length", "3", "--max-length", "10", "--output", str(output),
    ]
    assert main(args) == 0
    config_path = output / "resume.run-config.yaml"
    config_path.write_text("[]\n", encoding="utf-8")
    config_hash = hashlib.sha256(config_path.read_bytes()).hexdigest()
    checksum_path = output / "resume.checksums.sha256"
    checksum_lines = checksum_path.read_text(encoding="utf-8").splitlines()
    checksum_path.write_text(
        "\n".join(
            f"{config_hash}  resume.run-config.yaml"
            if line.endswith("  resume.run-config.yaml") else line
            for line in checksum_lines
        ) + "\n",
        encoding="utf-8",
    )

    with pytest.raises(SystemExit) as error:
        main(args + ["--resume"])
    assert error.value.code == 2


def test_invalid_cleavage_mode_combination_fails_before_output_creation(tmp_path):
    proteins = tmp_path / "invalid.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    output = tmp_path / "invalid-result"

    with pytest.raises(SystemExit) as error:
        main([
            "generate", "cleavage", "--proteins", str(proteins),
            "--cleavage-mode", "all", "trypsin", "--output", str(output),
        ])

    assert error.value.code == 2
    assert not output.exists()
    assert list(tmp_path.glob(".*.incomplete.*")) == []


def test_failed_run_removes_incomplete_directory(tmp_path):
    proteins = tmp_path / "failed.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    gff = tmp_path / "failed.gff3"
    gff.write_text(
        "ctg1\tx\tCDS\t1\t18\t.\t+\t0\tID=other;protein_id=other\n",
        encoding="utf-8",
    )
    output = tmp_path / "failed-output"

    with pytest.raises(SystemExit):
        main([
            "generate", "intact", "--proteins", str(proteins), "--gff", str(gff),
            "--min-length", "3", "--max-length", "10", "--output", str(output),
        ])

    assert not output.exists()
    assert list(tmp_path.glob(".*.incomplete.*")) == []


def test_log_open_failure_removes_incomplete_directory(tmp_path, monkeypatch):
    proteins = tmp_path / "log-open.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    output = tmp_path / "log-open-output"
    original_open = Path.open

    def fail_for_run_log(path, *args, **kwargs):
        if path.name.endswith(".run.log"):
            raise OSError("simulated log open failure")
        return original_open(path, *args, **kwargs)

    monkeypatch.setattr(Path, "open", fail_for_run_log)
    with pytest.raises(OSError, match="simulated log open failure"):
        main([
            "generate", "intact", "--proteins", str(proteins),
            "--min-length", "3", "--max-length", "10", "--output", str(output),
        ])

    assert not output.exists()
    assert list(tmp_path.glob(".*.incomplete.*")) == []


def test_failed_run_closes_sqlite_database(tmp_path, monkeypatch):
    proteins = tmp_path / "failed.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    gff = tmp_path / "failed.gff3"
    gff.write_text(
        "ctg1\tx\tCDS\t1\t18\t.\t+\t0\tID=other;protein_id=other\n",
        encoding="utf-8",
    )
    original_connect = sqlite3.connect
    closed: list[bool] = []

    class TrackingConnection(sqlite3.Connection):
        def close(self):
            closed.append(True)
            super().close()

    def tracking_connect(*args, **kwargs):
        return original_connect(*args, factory=TrackingConnection, **kwargs)

    monkeypatch.setattr(pipeline.sqlite3, "connect", tracking_connect)

    with pytest.raises(SystemExit):
        main([
            "generate", "intact", "--proteins", str(proteins), "--gff", str(gff),
            "--min-length", "3", "--max-length", "10",
            "--output", str(tmp_path / "failed-output"),
        ])

    assert closed == [True]


def test_schema_initialization_failure_closes_database_and_cleans_temp(
    tmp_path, monkeypatch
):
    proteins = tmp_path / "schema-failure.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    original_connect = sqlite3.connect
    closed: list[bool] = []

    class TrackingConnection(sqlite3.Connection):
        def close(self):
            closed.append(True)
            super().close()

    def tracking_connect(*args, **kwargs):
        return original_connect(*args, factory=TrackingConnection, **kwargs)

    def fail_schema(_database):
        raise RuntimeError("simulated schema failure")

    monkeypatch.setattr(pipeline.sqlite3, "connect", tracking_connect)
    monkeypatch.setattr(pipeline, "_initialize_sequence_database", fail_schema)
    output = tmp_path / "schema-failure-output"

    with pytest.raises(RuntimeError, match="simulated schema failure"):
        main([
            "generate", "intact", "--proteins", str(proteins),
            "--min-length", "3", "--max-length", "10", "--output", str(output),
        ])

    assert closed == [True]
    assert not output.exists()
    assert list(tmp_path.glob(".*.incomplete.*")) == []


def test_output_rename_failure_cleans_only_its_incomplete_directory(
    tmp_path, monkeypatch
):
    proteins = tmp_path / "rename-failure.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    output = tmp_path / "rename-failure-output"
    sentinel = tmp_path / ".unrelated.incomplete.keep"
    sentinel.mkdir()
    original_rename = Path.rename

    def fail_output_rename(path, target):
        if target == output:
            raise OSError("simulated rename failure")
        return original_rename(path, target)

    monkeypatch.setattr(Path, "rename", fail_output_rename)
    with pytest.raises(OSError, match="simulated rename failure"):
        main([
            "generate", "intact", "--proteins", str(proteins),
            "--min-length", "3", "--max-length", "10", "--output", str(output),
        ])

    assert not output.exists()
    assert sentinel.is_dir()
    assert list(tmp_path.glob(".rename-failure-output.incomplete.*")) == []
    assert not (tmp_path / ".rename-failure-output.genotopep.lock").exists()


def test_existing_output_lock_blocks_a_competing_generation(tmp_path, capsys):
    proteins = tmp_path / "locked.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    output = tmp_path / "locked-output"
    lock_path = tmp_path / ".locked-output.genotopep.lock"
    lock_path.write_text("held by another invocation\n", encoding="utf-8")

    with pytest.raises(SystemExit) as error:
        main([
            "generate", "intact", "--proteins", str(proteins),
            "--min-length", "3", "--max-length", "10", "--output", str(output),
        ])

    assert error.value.code == 2
    assert "generation lock already exists" in capsys.readouterr().err
    assert lock_path.read_text(encoding="utf-8") == "held by another invocation\n"
    assert not output.exists()
    assert list(tmp_path.glob(".locked-output.incomplete.*")) == []


def test_keyboard_interrupt_cleans_incomplete_directory(tmp_path, monkeypatch):
    proteins = tmp_path / "interrupt.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    output = tmp_path / "interrupt-output"

    def interrupt(*args, **kwargs):
        raise KeyboardInterrupt

    monkeypatch.setattr(pipeline, "_occurrences", interrupt)
    with pytest.raises(KeyboardInterrupt):
        main([
            "generate", "intact", "--proteins", str(proteins),
            "--min-length", "3", "--max-length", "10", "--output", str(output),
        ])

    assert not output.exists()
    assert list(tmp_path.glob(".*.incomplete.*")) == []
    assert list(tmp_path.glob(".*.genotopep.lock")) == []


def test_cleanup_failure_preserves_original_error_and_releases_lock(
    tmp_path, monkeypatch
):
    proteins = tmp_path / "cleanup-failure.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    output = tmp_path / "cleanup-failure-output"
    original_rmtree = pipeline.shutil.rmtree

    def fail_generation(*args, **kwargs):
        raise RuntimeError("simulated generation failure")

    def fail_incomplete_cleanup(path, *args, **kwargs):
        if path.name.startswith(".cleanup-failure-output.incomplete."):
            raise OSError("simulated cleanup failure")
        return original_rmtree(path, *args, **kwargs)

    monkeypatch.setattr(pipeline, "_occurrences", fail_generation)
    monkeypatch.setattr(pipeline.shutil, "rmtree", fail_incomplete_cleanup)
    with pytest.raises(RuntimeError, match="simulated generation failure") as error:
        main([
            "generate", "intact", "--proteins", str(proteins),
            "--min-length", "3", "--max-length", "10", "--output", str(output),
        ])

    notes = getattr(error.value, "__notes__", None)
    if notes is not None:
        assert any("simulated cleanup failure" in note for note in notes)
    assert not (tmp_path / ".cleanup-failure-output.genotopep.lock").exists()
    assert len(list(tmp_path.glob(".cleanup-failure-output.incomplete.*"))) == 1


@pytest.mark.parametrize(
    ("section", "key", "mutated_value"),
    [
        ("normalization", "case", "lower"),
        ("compression", "compresslevel", 9),
        ("compression", "embedded_filename", "input-name.faa"),
    ],
)
def test_resume_rejects_normalization_and_compression_contract_mutation(
    tmp_path, section, key, mutated_value
):
    proteins = tmp_path / "contract.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    output = tmp_path / "contract-output"
    args = [
        "generate", "intact", "--proteins", str(proteins),
        "--min-length", "3", "--max-length", "10", "--output", str(output),
    ]
    assert main(args) == 0
    config_path = output / "contract.run-config.yaml"
    config = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    config[section][key] = mutated_value
    config_path.write_text(
        yaml.safe_dump(config, sort_keys=False), encoding="utf-8"
    )
    config_hash = hashlib.sha256(config_path.read_bytes()).hexdigest()
    checksum_path = output / "contract.checksums.sha256"
    checksum_lines = checksum_path.read_text(encoding="utf-8").splitlines()
    checksum_path.write_text(
        "\n".join(
            f"{config_hash}  contract.run-config.yaml"
            if line.endswith("  contract.run-config.yaml") else line
            for line in checksum_lines
        ) + "\n",
        encoding="utf-8",
    )

    with pytest.raises(SystemExit) as error:
        main([*args, "--resume"])
    assert error.value.code == 2


def test_resume_accepts_identical_input_at_a_different_path(tmp_path):
    first = tmp_path / "first" / "same.faa"
    second = tmp_path / "second" / "same.faa"
    first.parent.mkdir()
    second.parent.mkdir()
    first.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    second.write_bytes(first.read_bytes())
    output = tmp_path / "resume-result"
    common = [
        "generate", "intact", "--min-length", "3", "--max-length", "10",
        "--output", str(output),
    ]

    assert main([*common, "--proteins", str(first)]) == 0
    assert main([*common, "--proteins", str(second), "--resume"]) == 0


def test_resume_accepts_renamed_input_and_gff_with_stable_sample_id(tmp_path):
    first_faa = tmp_path / "first" / "source.faa"
    second_faa = tmp_path / "second" / "renamed.faa"
    first_gff = tmp_path / "first" / "source.gff3"
    second_gff = tmp_path / "second" / "renamed.gff3"
    first_faa.parent.mkdir()
    second_faa.parent.mkdir()
    first_faa.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    first_gff.write_text(
        "ctg1\tx\tCDS\t1\t18\t.\t+\t0\tID=p1;protein_id=p1\n",
        encoding="utf-8",
    )
    second_faa.write_bytes(first_faa.read_bytes())
    second_gff.write_bytes(first_gff.read_bytes())
    output = tmp_path / "relocated-result"
    common = [
        "generate", "intact", "--sample-id", "stable-sample",
        "--min-length", "3", "--max-length", "10", "--output", str(output),
    ]

    assert main([
        *common, "--proteins", str(first_faa), "--gff", str(first_gff),
    ]) == 0
    assert main([
        *common, "--proteins", str(second_faa), "--gff", str(second_gff),
        "--resume",
    ]) == 0


def test_duplicate_fasta_ids_are_rejected(tmp_path):
    proteins = tmp_path / "duplicate.faa"
    proteins.write_text(">p1 first\nMKKLAV\n>p1 second\nAAAAAA\n", encoding="utf-8")
    output = tmp_path / "duplicate-output"

    with pytest.raises(SystemExit):
        main([
            "generate", "intact", "--proteins", str(proteins),
            "--min-length", "3", "--max-length", "10", "--output", str(output),
        ])

    assert not output.exists()
    assert list(tmp_path.glob(".*.incomplete.*")) == []


def test_duplicate_fasta_ids_are_rejected_in_gzip_input(tmp_path):
    proteins = tmp_path / "duplicate.faa.gz"
    with gzip.open(proteins, "wt", encoding="utf-8") as handle:
        handle.write(">p1 first\nMKKLAV\n>p1 second\nAAAAAA\n")
    output = tmp_path / "duplicate-gzip-output"

    with pytest.raises(SystemExit):
        main([
            "generate", "intact", "--proteins", str(proteins),
            "--min-length", "3", "--max-length", "10", "--output", str(output),
        ])

    assert not output.exists()
    assert list(tmp_path.glob(".*.incomplete.*")) == []


@pytest.mark.parametrize("control", ["\t", "\x01", "\u0085"])
def test_fasta_header_control_characters_are_rejected(tmp_path, control):
    proteins = tmp_path / "control.faa"
    proteins.write_text(f">p1{control}unsafe\nMKKLAV\n", encoding="utf-8")
    output = tmp_path / "control-output"

    with pytest.raises(SystemExit):
        main([
            "generate", "intact", "--proteins", str(proteins),
            "--min-length", "3", "--max-length", "10", "--output", str(output),
        ])

    assert not output.exists()
    assert list(tmp_path.glob(".*.incomplete.*")) == []


def test_trailing_tab_in_fasta_header_is_rejected(tmp_path):
    proteins = tmp_path / "trailing-tab.faa"
    proteins.write_bytes(b">p1\t\nMKKLAV\n")
    output = tmp_path / "trailing-tab-output"

    with pytest.raises(SystemExit):
        main([
            "generate", "intact", "--proteins", str(proteins),
            "--min-length", "3", "--max-length", "10", "--output", str(output),
        ])

    assert not output.exists()
    assert list(tmp_path.glob(".*.incomplete.*")) == []


def test_strategy_specific_options_are_rejected_outside_their_strategy(tmp_path):
    proteins = tmp_path / "options.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")

    with pytest.raises(SystemExit):
        main([
            "generate", "intact", "--proteins", str(proteins),
            "--cleavage-mode", "all", "--output", str(tmp_path / "bad-cleavage"),
        ])
    with pytest.raises(SystemExit):
        main([
            "generate", "intact", "--proteins", str(proteins),
            "--stride", "1", "--output", str(tmp_path / "bad-stride"),
        ])


def test_estimate_accepts_two_strategies_and_reports_exact_counts(tmp_path, capsys):
    proteins = tmp_path / "estimate.faa"
    proteins.write_text(">p1\nMKKLAV\n>p2\nAAAA\n", encoding="utf-8")

    assert main([
        "estimate", "intact", "windows", "--proteins", str(proteins),
        "--min-length", "3", "--max-length", "4",
    ]) == 0

    report = json.loads(capsys.readouterr().out)
    assert report["schema_version"] == 1
    assert report["source_proteins"] == 2
    assert report["total_protein_aa"] == 10
    assert report["strategies"] == {
        "intact": {"occurrences": 1, "exclusions": 0},
        "windows": {"occurrences": 10, "exclusions": 0},
    }
    assert report["warnings"] == []
    assert list(tmp_path.iterdir()) == [proteins]


def test_scale_warning_activates_at_exact_threshold():
    threshold = pipeline.LARGE_CANDIDATE_THRESHOLD
    counts = {"windows": {"occurrences": threshold - 1, "exclusions": 1}}

    assert pipeline._scale_warnings(counts) == [
        {
            "code": "large_candidate_universe",
            "strategy": "windows",
            "candidate_events": threshold,
            "threshold": threshold,
            "message": (
                "Estimated generation may require substantial runtime and storage; "
                "provision resources using representative local measurements."
            ),
        }
    ]


def test_estimate_all_expands_to_three_strategies(tmp_path, capsys):
    proteins = tmp_path / "estimate-all.faa"
    proteins.write_text(">p1\nAMKRF\n", encoding="utf-8")

    assert main([
        "estimate", "all", "--proteins", str(proteins),
        "--min-length", "1", "--max-length", "5",
        "--cleavage-mode", "trypsin", "cnbr",
    ]) == 0

    report = json.loads(capsys.readouterr().out)
    assert list(report["strategies"]) == ["intact", "windows", "cleavage"]
    assert report["strategies"]["intact"]["occurrences"] == 1
    assert report["strategies"]["windows"]["occurrences"] == 15
    assert report["strategies"]["cleavage"]["occurrences"] == 10


def test_estimate_defaults_to_all_when_strategy_is_omitted(tmp_path, capsys):
    proteins = tmp_path / "estimate-default.faa"
    proteins.write_text(">p1\nAMKRF\n", encoding="utf-8")

    assert main([
        "estimate", "--proteins", str(proteins),
        "--min-length", "1", "--max-length", "5",
    ]) == 0

    report = json.loads(capsys.readouterr().out)
    assert list(report["strategies"]) == ["intact", "windows", "cleavage"]
    assert list(tmp_path.iterdir()) == [proteins]


def test_estimate_rejects_all_combined_with_individual_strategy(tmp_path):
    proteins = tmp_path / "invalid-estimate.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")

    with pytest.raises(SystemExit) as error:
        main([
            "estimate", "all", "intact", "--proteins", str(proteins),
        ])

    assert error.value.code == 2


def test_estimate_windows_preserves_global_stride_alignment(tmp_path, capsys):
    proteins = tmp_path / "stride.faa"
    proteins.write_text(">p1\nXAAAA\n", encoding="utf-8")

    assert main([
        "estimate", "windows", "--proteins", str(proteins),
        "--min-length", "2", "--max-length", "2", "--stride", "2",
    ]) == 0

    report = json.loads(capsys.readouterr().out)
    assert report["strategies"]["windows"] == {
        "occurrences": 1,
        "exclusions": 1,
    }


def test_estimate_reports_totals_and_large_candidate_warning(tmp_path, capsys):
    proteins = tmp_path / "large.faa"
    with proteins.open("w", encoding="utf-8") as handle:
        for index in range(1000):
            handle.write(f">p{index}\n{'A' * 300}\n")

    assert main([
        "estimate", "windows", "--proteins", str(proteins),
        "--min-length", "10", "--max-length", "50", "--stride", "1",
    ]) == 0

    report = json.loads(capsys.readouterr().out)
    assert report["total_occurrences"] == 11_111_000
    assert report["total_exclusions"] == 0
    assert report["total_candidate_events"] == 11_111_000
    assert report["warnings"] == [
        {
            "code": "large_candidate_universe",
            "strategy": "windows",
            "candidate_events": 11_111_000,
            "threshold": 10_000_000,
            "message": (
                "Estimated generation may require substantial runtime and storage; "
                "provision resources using representative local measurements."
            ),
        }
    ]


def test_estimate_rejects_options_for_unselected_strategies(tmp_path):
    proteins = tmp_path / "estimate-options.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")

    with pytest.raises(SystemExit):
        main([
            "estimate", "intact", "--proteins", str(proteins),
            "--stride", "2",
        ])
    with pytest.raises(SystemExit):
        main([
            "estimate", "intact", "windows", "--proteins", str(proteins),
            "--cleavage-mode", "trypsin",
        ])


def test_estimate_counts_match_generation_manifests(tmp_path, capsys):
    proteins = tmp_path / "differential.faa"
    proteins.write_text(">p1\nAMKXRF\n", encoding="utf-8")
    common = [
        "--proteins", str(proteins), "--min-length", "1", "--max-length", "6",
    ]

    assert main([
        "estimate", "all", *common, "--stride", "2",
        "--cleavage-mode", "trypsin", "cnbr",
    ]) == 0
    estimate = json.loads(capsys.readouterr().out)

    generation_options = {
        "intact": [],
        "windows": ["--stride", "2"],
        "cleavage": ["--cleavage-mode", "trypsin", "cnbr"],
    }
    for strategy, options in generation_options.items():
        output = tmp_path / f"generated-{strategy}"
        assert main([
            "generate", strategy, *common, *options, "--output", str(output),
        ]) == 0
        manifest = json.loads(
            (output / "differential.manifest.json").read_text(encoding="utf-8")
        )
        assert estimate["strategies"][strategy] == {
            "occurrences": manifest["counts"]["occurrences"],
            "exclusions": manifest["counts"]["exclusions"],
        }


def test_estimate_rejects_invalid_min_orf_aa_for_faa(tmp_path):
    proteins = tmp_path / "invalid-min-orf.faa"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")

    with pytest.raises(SystemExit):
        main([
            "estimate", "intact", "--proteins", str(proteins),
            "--min-orf-aa", "0",
        ])


def test_run_estimate_requires_exactly_one_input_route(tmp_path):
    proteins = tmp_path / "both.faa"
    assembly = tmp_path / "both.fna"
    proteins.write_text(">p1\nMKKLAV\n", encoding="utf-8")
    assembly.write_text(">c1\nATGAAAAAAAAAAAAAAAAAAAAAAAAAAAAAATAA\n", encoding="utf-8")

    with pytest.raises(ValueError, match="exactly one"):
        run_estimate(
            strategies=("intact",),
            proteins=proteins,
            assembly=assembly,
            gff=None,
            min_length=1,
            max_length=10,
            stride=1,
            cleavage_modes=("all",),
            min_orf_aa=10,
        )
