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
    assert "manifest schema 2" in readme
    assert "estimate json schema 1" in readme
    assert "stable `--sample-id`" in readme
    assert "unique peptides <= retained occurrences" in readme
    assert "exclusion count is occurrence-level" in readme
    assert "faa input without gff3" in readme
    assert "[changelog.md](changelog.md)" in readme
    assert "## changes from 0.1.x" not in readme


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


def test_patch_release_metadata_and_changelog_are_0_2_0_2():
    pyproject = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    package_init = (ROOT / "src" / "genotopep" / "__init__.py").read_text(
        encoding="utf-8"
    )
    changelog = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8")

    assert 'version = "0.2.0.2"' in pyproject
    assert '__version__ = "0.2.0.2"' in package_init
    assert "## [0.2.0.2] - 2026-10-14" in changelog
    assert "compare/v0.2.0.1...v0.2.0.2" in changelog
    assert "compare/v0.2.0.2...HEAD" in changelog


def test_readme_documents_version_independent_bioconda_install():
    readme = (ROOT / "README.md").read_text(encoding="utf-8").lower()

    assert "conda install -c conda-forge -c bioconda genotopep" in readme
    assert "https://anaconda.org/bioconda/genotopep" in readme
    assert "new releases are published to pypi first" in readme
    assert "genotopep=" not in readme
    assert "local 0.2.0 development tree" not in readme
    assert "not yet published to bioconda" not in readme


def test_readme_has_badges_quickstart_and_requested_heading_order():
    readme = (ROOT / "README.md").read_text(encoding="utf-8").lower()

    for badge in ("pypi", "bioconda", "license", "ci"):
        assert f"![{badge}]" in readme

    headings = [
        "## installation",
        "## quickstart",
        "## input routes",
        "## generation strategies",
        "## pre-generation estimates",
        "## outputs",
        "## reproducibility",
        "## gff3 mapping scope",
        "## references",
        "## license",
    ]
    assert [readme.index(heading) for heading in headings] == sorted(
        readme.index(heading) for heading in headings
    )
    quickstart = readme[readme.index("## quickstart") : readme.index("## input routes")]
    assert "genotopep estimate" in quickstart
    assert "genotopep generate windows" in quickstart
    assert "windows strategy candidate counts grow rapidly" in quickstart
    assert "run `genotopep estimate` first" in quickstart
    assert (
        quickstart.index("genotopep estimate")
        < quickstart.index("genotopep generate windows")
        < quickstart.index("windows strategy candidate counts grow rapidly")
        < quickstart.index("main output files")
    )


def test_output_schema_is_split_from_readme_and_documents_conditional_empties():
    readme = (ROOT / "README.md").read_text(encoding="utf-8").lower()
    schema = (ROOT / "docs" / "OUTPUT_SCHEMA.md").read_text(encoding="utf-8").lower()

    assert "[output schema](docs/output_schema.md)" in readme
    assert "many-to-one relationship" in readme
    assert "must not be added as row counts" in readme
    assert "columns intentionally duplicate the sequences" in readme
    assert "### occurrence tsv columns" not in readme
    assert "### exclusion tsv columns" not in readme

    assert "### occurrence tsv columns" in schema
    assert "### exclusion tsv columns" in schema
    assert "### orf tsv columns" in schema
    assert schema.index("`coordinate_scope`") < schema.index("| # | column")
    assert "`protein_only`" in schema
    assert "columns 13–18" in schema
    assert "columns 19–20 are populated only for `windows`" in schema
    assert "columns 21–23 are populated only for `cleavage`" in schema
    assert "columns 24–26 are populated only for fna input" in schema
    assert "pandas" in schema and "`nan`" in schema

    occurrence_table = schema[
        schema.index("### occurrence tsv columns") : schema.index("### exclusion tsv columns")
    ]
    exclusion_table = schema[
        schema.index("### exclusion tsv columns") : schema.index("### orf tsv columns")
    ]
    orf_table = schema[schema.index("### orf tsv columns") :]
    assert sum(line.startswith("| ") and line[2:3].isdigit() for line in occurrence_table.splitlines()) == 26
    assert sum(line.startswith("| ") and line[2:3].isdigit() for line in exclusion_table.splitlines()) == 10
    assert sum(line.startswith("| ") and line[2:3].isdigit() for line in orf_table.splitlines()) == 15
