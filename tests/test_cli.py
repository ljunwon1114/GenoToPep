import csv
import gzip
import json

import pytest
import yaml

from genotopep.cli import main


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
    assert config["runtime"]["python"]
    assert set(config["code_identity"]) == {
        "annotations.py", "cli.py", "core.py", "generation.py", "orfs.py", "pipeline.py"
    }
    assert manifest["status"] == "complete"
    assert manifest["counts"] == {"unique_peptides": 1, "occurrences": 2, "exclusions": 0}
    assert (output / f"{prefix}.command.txt").is_file()
    assert (output / f"{prefix}.run.log").is_file()
    assert (output / f"{prefix}.checksums.sha256").is_file()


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
