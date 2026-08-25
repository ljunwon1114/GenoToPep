from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_publish_workflow_verifies_the_exact_release_artifact():
    workflow = (ROOT / ".github/workflows/publish.yml").read_text(encoding="utf-8")

    required_contracts = [
        "github.event.release.tag_name",
        "Verify release tag matches project version",
        "python -m ruff check src tests",
        "python -m twine check dist/*",
        "Install built wheel",
        "python -m pytest -q",
        "python -m pip check",
        "pypa/gh-action-pypi-publish@release/v1",
    ]
    for contract in required_contracts:
        assert contract in workflow


def test_ci_covers_declared_python_and_platform_matrix():
    workflow = (ROOT / ".github/workflows/ci.yml").read_text(encoding="utf-8")

    for version in ("3.10", "3.11", "3.12", "3.13", "3.14"):
        assert f'"{version}"' in workflow
    assert "macos-latest" in workflow
    assert "windows-latest" in workflow


def test_readme_documents_integrity_trust_model_and_schema_migration():
    readme = (ROOT / "README.md").read_text(encoding="utf-8").lower()

    assert "not authentication" in readme
    assert "changes from 0.1.x" in readme
    assert "manifest schema 2" in readme
    assert "estimate json schema 1" in readme
    assert "stable `--sample-id`" in readme
    assert "unique peptides <= retained occurrences" in readme
    assert "exclusion count is occurrence-level" in readme
    assert "faa input without gff3" in readme


def test_changelog_documents_the_0_2_0_breaking_changes():
    changelog = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8").lower()

    required = [
        "0.2.0",
        "manifest schema 1",
        "manifest schema 2",
        "cannot resume",
        "lexicographic",
        "peptide set is unchanged",
        "duplicate fasta",
        "control character",
        "compresslevel 6",
    ]
    for contract in required:
        assert contract in changelog


def test_readme_documents_current_bioconda_install_without_claiming_local_release():
    readme = (ROOT / "README.md").read_text(encoding="utf-8").lower()

    assert "conda install -c conda-forge -c bioconda genotopep" in readme
    assert "genotopep=0.1.0.1" in readme
    assert "local 0.2.0 development tree" in readme
    assert "not yet published to bioconda" in readme


def test_readme_documents_conditional_columns_and_output_relationships():
    readme = (ROOT / "README.md").read_text(encoding="utf-8").lower()

    required = [
        "interpret `coordinate_scope` before the genomic-coordinate columns",
        "`protein_only` means genomic mapping is unavailable",
        "not applicable to that generation strategy",
        "many-to-one relationship",
        "must not be added as row counts",
        "columns intentionally duplicate the sequences",
    ]
    for contract in required:
        assert contract in readme
