from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import os
import shlex
import shutil
import sqlite3
import sys
import uuid
from bisect import bisect_left, bisect_right
from collections.abc import Callable, Iterator, Mapping
from contextlib import ExitStack, contextmanager
from dataclasses import asdict, dataclass, fields
from datetime import datetime, timezone
from pathlib import Path
from typing import TextIO

import pyrodigal
import yaml

from . import __version__
from .annotations import (
    CdsFeature,
    build_feature_index,
    map_peptide_to_genome,
    parse_gff3,
    resolve_protein_feature,
)
from .core import peptide_id, read_fasta
from .generation import (
    cleavage_boundaries,
    generate_cleavage,
    generate_intact,
    generate_windows,
    normalize_cleavage_modes,
)
from .orfs import OrfRecord, build_gene_finder, call_orfs

CANONICAL_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
SCHEMA_VERSION = 2
LARGE_CANDIDATE_THRESHOLD = 10_000_000
GZIP_COMPRESSLEVEL = 6


@dataclass(frozen=True)
class SourceProtein:
    id: str
    header: str
    sequence: str
    source_input_type: str
    contig_id: str | None = None
    gene_start: int | None = None
    gene_end: int | None = None
    strand: str | None = None
    phase: int | None = None
    translation_table: int | None = None
    orf_caller: str | None = None
    orf_caller_version: str | None = None
    min_gene_nt: int | None = None
    gff_feature: CdsFeature | None = None


@dataclass
class InputAudit:
    record_count: int = 0
    total_symbols: int = 0


KNOWN_FASTA_SUFFIXES = (".fna.gz", ".faa.gz", ".fasta.gz", ".fa.gz", ".fna", ".faa", ".fasta", ".fa")


def input_prefix(path: str | Path, sample_id: str | None = None) -> str:
    raw = sample_id or Path(path).name
    if sample_id is None:
        lower = raw.lower()
        for suffix in KNOWN_FASTA_SUFFIXES:
            if lower.endswith(suffix):
                raw = raw[: -len(suffix)]
                break
    safe = "".join(char if char.isalnum() or char in "._-" else "_" for char in raw)
    if not safe or safe in {".", ".."}:
        raise ValueError("input filename or sample ID does not yield a safe output prefix")
    return safe


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def semantic_code_identity() -> dict[str, str]:
    package_dir = Path(__file__).parent
    names = (
        "annotations.py",
        "cli.py",
        "core.py",
        "generation.py",
        "orfs.py",
        "pipeline.py",
    )
    return {name: sha256_file(package_dir / name) for name in names}


@contextmanager
def deterministic_gzip_text(path: Path) -> Iterator[TextIO]:
    with (
        path.open("wb") as raw,
        gzip.GzipFile(
            filename="",
            mode="wb",
            fileobj=raw,
            mtime=0,
            compresslevel=GZIP_COMPRESSLEVEL,
        ) as compressed,
        io.TextIOWrapper(compressed, encoding="utf-8", newline="") as text,
    ):
        yield text


def _acquire_generation_lock(output: Path) -> tuple[Path, str]:
    output.parent.mkdir(parents=True, exist_ok=True)
    lock_path = output.parent / f".{output.name}.genotopep.lock"
    token = f"pid={os.getpid()} uuid={uuid.uuid4().hex}\n"
    try:
        descriptor = os.open(lock_path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
    except FileExistsError as error:
        raise FileExistsError(
            f"generation lock already exists for output {output}: {lock_path}"
        ) from error
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as handle:
            handle.write(token)
    except BaseException:
        lock_path.unlink(missing_ok=True)
        raise
    return lock_path, token


def _release_generation_lock(lock_path: Path, token: str) -> None:
    try:
        if lock_path.read_text(encoding="utf-8") == token:
            lock_path.unlink()
    except OSError:
        pass


def _faa_sources(
    path: Path, gff_path: Path | None, audit: InputAudit
) -> Iterator[SourceProtein]:
    feature_index = build_feature_index(parse_gff3(gff_path)) if gff_path else None
    for record in read_fasta(path):
        audit.record_count += 1
        audit.total_symbols += len(record.sequence)
        feature = resolve_protein_feature(record.id, feature_index) if feature_index is not None else None
        yield SourceProtein(
            id=record.id,
            header=record.description,
            sequence=record.sequence.rstrip("*").upper(),
            source_input_type="faa",
            contig_id=feature.contig_id if feature else None,
            gene_start=feature.start if feature else None,
            gene_end=feature.end if feature else None,
            strand=feature.strand if feature else None,
            phase=feature.phase if feature else None,
            gff_feature=feature,
        )


def _assembly_sources(
    path: Path,
    min_orf_aa: int,
    write_orf: Callable[[OrfRecord], None],
    audit: InputAudit,
) -> Iterator[SourceProtein]:
    finder = build_gene_finder(min_orf_aa)
    for contig in read_fasta(path):
        audit.record_count += 1
        audit.total_symbols += len(contig.sequence)
        for orf in call_orfs(
            contig.id,
            contig.sequence.upper(),
            min_protein_aa=min_orf_aa,
            finder=finder,
        ):
            write_orf(orf)
            yield SourceProtein(
                id=orf.id,
                header=orf.id,
                sequence=orf.protein_sequence.upper(),
                source_input_type="fna",
                contig_id=orf.contig_id,
                gene_start=orf.start,
                gene_end=orf.end,
                strand=orf.strand,
                phase=0,
                translation_table=orf.translation_table,
                orf_caller=orf.caller,
                orf_caller_version=orf.caller_version,
                min_gene_nt=orf.min_gene_nt,
                gff_feature=CdsFeature(orf.contig_id, orf.start, orf.end, orf.strand, 0, {"ID": orf.id}),
            )


def _occurrences(source: SourceProtein, strategy: str, min_length: int, max_length: int, stride: int, cleavage_modes: tuple[str, ...]):
    if strategy == "intact":
        return generate_intact(source.sequence, min_length=min_length, max_length=max_length)
    if strategy == "windows":
        return generate_windows(source.sequence, min_length=min_length, max_length=max_length, stride=stride)
    if strategy == "cleavage":
        return generate_cleavage(source.sequence, min_length=min_length, max_length=max_length, modes=cleavage_modes)
    raise ValueError(f"unsupported strategy: {strategy}")


def _window_count(length: int, min_length: int, max_length: int, stride: int) -> int:
    return sum(
        (length - window_length) // stride + 1
        for window_length in range(min_length, min(max_length, length) + 1)
    )


def _canonical_runs(sequence: str) -> Iterator[tuple[int, int]]:
    run_start: int | None = None
    for index, residue in enumerate(sequence):
        if residue in CANONICAL_AA:
            if run_start is None:
                run_start = index
        elif run_start is not None:
            yield run_start, index
            run_start = None
    if run_start is not None:
        yield run_start, len(sequence)


def _valid_window_count(
    sequence: str, min_length: int, max_length: int, stride: int
) -> int:
    count = 0
    for run_start, run_end in _canonical_runs(sequence):
        first_start = ((run_start + stride - 1) // stride) * stride
        for window_length in range(
            min_length, min(max_length, run_end - run_start) + 1
        ):
            last_start = run_end - window_length
            if first_start <= last_start:
                count += (last_start - first_start) // stride + 1
    return count


def _estimate_source_strategy(
    sequence: str,
    strategy: str,
    min_length: int,
    max_length: int,
    stride: int,
    cleavage_modes: tuple[str, ...],
) -> tuple[int, int]:
    if strategy == "intact":
        total = int(min_length <= len(sequence) <= max_length)
        valid = total if set(sequence) <= CANONICAL_AA else 0
    elif strategy == "windows":
        total = _window_count(len(sequence), min_length, max_length, stride)
        valid = _valid_window_count(sequence, min_length, max_length, stride)
    elif strategy == "cleavage":
        boundaries = cleavage_boundaries(sequence, cleavage_modes)
        invalid_positions = [
            index for index, residue in enumerate(sequence) if residue not in CANONICAL_AA
        ]
        total = 0
        valid = 0
        for left_index, start in enumerate(boundaries[:-1]):
            lower = start + min_length
            upper = start + max_length
            first = bisect_left(boundaries, lower, left_index + 1)
            total += bisect_right(boundaries, upper, first) - first
            invalid_index = bisect_left(invalid_positions, start)
            if invalid_index < len(invalid_positions):
                upper = min(upper, invalid_positions[invalid_index])
            valid += max(0, bisect_right(boundaries, upper, first) - first)
    else:
        raise ValueError(f"unsupported estimate strategy: {strategy}")
    return valid, total - valid


def _scale_warnings(
    counts: Mapping[str, Mapping[str, int]],
) -> list[dict[str, int | str]]:
    warnings: list[dict[str, int | str]] = []
    for strategy, strategy_counts in counts.items():
        candidate_events = (
            strategy_counts["occurrences"] + strategy_counts["exclusions"]
        )
        if candidate_events >= LARGE_CANDIDATE_THRESHOLD:
            warnings.append({
                "code": "large_candidate_universe",
                "strategy": strategy,
                "candidate_events": candidate_events,
                "threshold": LARGE_CANDIDATE_THRESHOLD,
                "message": (
                    "Estimated generation may require substantial runtime and storage; "
                    "provision resources using representative local measurements."
                ),
            })
    return warnings


def run_estimate(
    *,
    strategies: tuple[str, ...],
    proteins: Path | None,
    assembly: Path | None,
    gff: Path | None,
    min_length: int,
    max_length: int,
    stride: int,
    cleavage_modes: tuple[str, ...],
    min_orf_aa: int,
) -> dict[str, object]:
    if (proteins is None) == (assembly is None):
        raise ValueError("exactly one of proteins or assembly must be provided")
    if gff is not None and proteins is None:
        raise ValueError("--gff is only valid with --proteins")
    if min_length < 1 or max_length < min_length:
        raise ValueError("length range must satisfy 1 <= min-length <= max-length")
    if stride < 1:
        raise ValueError("stride must be at least 1")
    if min_orf_aa < 1:
        raise ValueError("min_orf_aa must be at least 1")
    input_path = proteins or assembly
    assert input_path is not None
    if not input_path.is_file():
        raise ValueError(f"input does not exist: {input_path}")
    if gff is not None and not gff.is_file():
        raise ValueError(f"GFF3 input does not exist: {gff}")
    normalized_modes = normalize_cleavage_modes(cleavage_modes)
    audit = InputAudit()
    if proteins is not None:
        sources = _faa_sources(proteins, gff, audit)
    else:
        assert assembly is not None
        sources = _assembly_sources(assembly, min_orf_aa, lambda _orf: None, audit)
    counts = {
        strategy: {"occurrences": 0, "exclusions": 0}
        for strategy in strategies
    }
    source_proteins = 0
    total_protein_aa = 0
    for source in sources:
        source_proteins += 1
        total_protein_aa += len(source.sequence)
        for strategy in strategies:
            occurrences, exclusions = _estimate_source_strategy(
                source.sequence,
                strategy,
                min_length,
                max_length,
                stride,
                normalized_modes,
            )
            counts[strategy]["occurrences"] += occurrences
            counts[strategy]["exclusions"] += exclusions
    total_occurrences = sum(
        strategy_counts["occurrences"] for strategy_counts in counts.values()
    )
    total_exclusions = sum(
        strategy_counts["exclusions"] for strategy_counts in counts.values()
    )
    return {
        "schema_version": 1,
        "source_proteins": source_proteins,
        "total_protein_aa": total_protein_aa,
        "strategies": counts,
        "total_occurrences": total_occurrences,
        "total_exclusions": total_exclusions,
        "total_candidate_events": total_occurrences + total_exclusions,
        "warnings": _scale_warnings(counts),
    }


OCCURRENCE_FIELDS = [
    "peptide_id", "peptide_sequence", "peptide_length", "generation_strategy",
    "source_input_type", "source_gene_id", "parent_protein_id", "original_protein_header",
    "protein_length", "peptide_start_aa_1based", "peptide_end_aa_1based",
    "coordinate_scope", "parent_contig", "gene_start_nt_1based", "gene_end_nt_1based",
    "gene_strand", "peptide_start_nt_1based", "peptide_end_nt_1based",
    "window_length", "window_stride", "cleavage_modes", "elementary_fragment_count",
    "internal_boundaries_joined", "orf_caller", "orf_caller_version", "min_gene_nt",
]

EXCLUSION_FIELDS = [
    "source_input_type",
    "source_gene_id",
    "parent_protein_id",
    "original_protein_header",
    "protein_length",
    "generation_strategy",
    "reason",
    "excluded_occurrences",
    "noncanonical_positions_aa_1based",
    "noncanonical_residues",
]


def _initialize_sequence_database(database: sqlite3.Connection) -> None:
    database.execute("PRAGMA journal_mode = OFF")
    database.execute("PRAGMA synchronous = OFF")
    database.execute("PRAGMA locking_mode = EXCLUSIVE")
    database.execute(
        "CREATE TABLE peptides (sequence TEXT PRIMARY KEY NOT NULL) WITHOUT ROWID"
    )


def _payload_paths(directory: Path, prefix: str, strategy: str) -> dict[str, Path]:
    return {
        "peptides_faa": directory / f"{prefix}.{strategy}.peptides.faa.gz",
        "peptide_occurrences_tsv": (
            directory / f"{prefix}.{strategy}.peptide_occurrences.tsv.gz"
        ),
        "exclusions_tsv": directory / f"{prefix}.{strategy}.exclusions.tsv.gz",
    }


def _combined_payload_sha256(payload_hashes: Mapping[str, str]) -> str:
    digest = hashlib.sha256()
    for role in sorted(payload_hashes):
        digest.update(role.encode("utf-8"))
        digest.update(b"\0")
        digest.update(payload_hashes[role].encode("ascii"))
        digest.update(b"\n")
    return digest.hexdigest()


def _expected_payload_names(prefix: str, strategy: str, input_type: str) -> set[str]:
    names = {
        f"{prefix}.command.txt",
        f"{prefix}.run-config.yaml",
        f"{prefix}.run.log",
        f"{prefix}.{strategy}.peptides.faa.gz",
        f"{prefix}.{strategy}.peptide_occurrences.tsv.gz",
        f"{prefix}.{strategy}.exclusions.tsv.gz",
    }
    if input_type == "fna":
        names.update(
            {
                f"{prefix}.orfs.faa.gz",
                f"{prefix}.orfs.fna.gz",
                f"{prefix}.orfs.gff3.gz",
                f"{prefix}.orfs.tsv.gz",
            }
        )
    return names


def _verify_complete_resume(
    *,
    output: Path,
    prefix: str,
    input_path: Path,
    input_type: str,
    gff: Path | None,
    strategy: str,
    min_length: int,
    max_length: int,
    stride: int,
    cleavage_modes: tuple[str, ...],
    min_orf_aa: int,
) -> None:
    manifest_path = output / f"{prefix}.manifest.json"
    config_path = output / f"{prefix}.run-config.yaml"
    checksum_path = output / f"{prefix}.checksums.sha256"
    if not manifest_path.is_file() or not config_path.is_file() or not checksum_path.is_file():
        raise ValueError("resume requires a complete manifest, configuration, and checksum file")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if (
        not isinstance(manifest, Mapping)
        or manifest.get("schema_version") != SCHEMA_VERSION
        or manifest.get("status") != "complete"
        or manifest.get("genotopep_version") != __version__
    ):
        raise ValueError("resume manifest is incomplete or belongs to another GenoToPep version")
    expected_payload_names = _expected_payload_names(prefix, strategy, input_type)
    if (
        manifest.get("config_file") != config_path.name
        or manifest.get("outputs") != sorted(expected_payload_names)
    ):
        raise ValueError("resume manifest output inventory does not match the requested run")
    config = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    if not isinstance(config, Mapping):
        raise ValueError("resume configuration is malformed")  # noqa: TRY004 - invalid file content
    input_config = config.get("input")
    strategy_config = config.get("strategy")
    if not isinstance(input_config, Mapping) or not isinstance(strategy_config, Mapping):
        raise ValueError(  # noqa: TRY004 - invalid file content
            "resume configuration is missing required sections"
        )
    expected_modes = list(normalize_cleavage_modes(cleavage_modes)) if strategy == "cleavage" else []
    expected_orf_calling = {
        "engine": "pyrodigal" if input_type == "fna" else None,
        "version": pyrodigal.__version__ if input_type == "fna" else None,
        "mode": "meta" if input_type == "fna" else None,
        "min_protein_aa": min_orf_aa if input_type == "fna" else None,
        "min_gene_nt": min_orf_aa * 3 + 3 if input_type == "fna" else None,
        "closed": False if input_type == "fna" else None,
        "max_overlap": 0 if input_type == "fna" else None,
    }
    checks = [
        (config.get("schema_version"), SCHEMA_VERSION),
        (config.get("code_identity"), semantic_code_identity()),
        (input_config.get("type"), input_type),
        (input_config.get("sha256"), sha256_file(input_path)),
        (input_config.get("size_bytes"), input_path.stat().st_size),
        (input_config.get("gff_sha256"), sha256_file(gff) if gff else None),
        (strategy_config.get("name"), strategy),
        (strategy_config.get("min_length"), min_length),
        (strategy_config.get("max_length"), max_length),
        (strategy_config.get("stride"), stride if strategy == "windows" else None),
        (strategy_config.get("cleavage_modes"), expected_modes),
        (config.get("orf_calling"), expected_orf_calling),
        (
            config.get("normalization"),
            {
                "terminal_stop": "remove",
                "allowed_alphabet": "canonical_20",
                "case": "upper",
                "peptide_identity": "sha256_exact_sequence",
            },
        ),
        (
            config.get("compression"),
            {
                "format": "gzip",
                "compresslevel": GZIP_COMPRESSLEVEL,
                "embedded_filename": "",
                "mtime": 0,
            },
        ),
    ]
    if any(observed != expected for observed, expected in checks):
        raise ValueError("resume parameters or input fingerprints do not match the completed run")
    expected_payload_paths = _payload_paths(output, prefix, strategy)
    payload_files = manifest.get("payload_files")
    if not isinstance(payload_files, Mapping) or set(payload_files) != set(
        expected_payload_paths
    ):
        raise ValueError("resume payload inventory is malformed")
    payload_hashes: dict[str, str] = {}
    for role, path in expected_payload_paths.items():
        entry = payload_files.get(role)
        if not isinstance(entry, Mapping) or entry.get("filename") != path.name:
            raise ValueError("resume payload inventory does not match the requested run")
        if not path.is_file():
            raise ValueError(f"resume payload is missing: {path.name}")
        actual_hash = sha256_file(path)
        if entry.get("sha256") != actual_hash:
            raise ValueError(f"resume payload checksum failed for {path.name}")
        payload_hashes[role] = actual_hash
    if manifest.get("payload_sha256") != _combined_payload_sha256(payload_hashes):
        raise ValueError("resume combined payload checksum failed")
    checksum_lines = checksum_path.read_text(encoding="utf-8").splitlines()
    if not checksum_lines:
        raise ValueError("resume checksum manifest is empty")
    checksum_entries: list[tuple[str, str]] = []
    for line in checksum_lines:
        expected_hash, filename = line.split(maxsplit=1)
        if len(expected_hash) != 64 or any(char not in "0123456789abcdef" for char in expected_hash):
            raise ValueError("resume checksum hash is malformed")
        filename = filename.strip()
        if (
            not filename
            or filename in {".", ".."}
            or Path(filename).is_absolute()
            or Path(filename).name != filename
            or "/" in filename
            or "\\" in filename
        ):
            raise ValueError(f"resume checksum filename is unsafe: {filename}")
        checksum_entries.append((expected_hash, filename))
    checksum_names = [filename for _, filename in checksum_entries]
    if len(checksum_names) != len(set(checksum_names)):
        raise ValueError("resume checksum manifest contains duplicate filenames")
    expected_checksum_names = expected_payload_names | {manifest_path.name}
    if set(checksum_names) != expected_checksum_names:
        raise ValueError("resume checksum inventory does not match the completed run")
    actual_names = {path.name for path in output.iterdir()}
    if actual_names != expected_checksum_names | {checksum_path.name}:
        raise ValueError("resume output directory inventory does not match the completed run")
    for expected_hash, filename in checksum_entries:
        path = output / filename
        if not path.is_file() or sha256_file(path) != expected_hash:
            raise ValueError(f"resume checksum validation failed for {filename}")


def run_generation(
    *,
    strategy: str,
    proteins: Path | None,
    assembly: Path | None,
    gff: Path | None,
    output: Path,
    min_length: int,
    max_length: int,
    stride: int,
    cleavage_modes: tuple[str, ...],
    min_orf_aa: int,
    sample_id: str | None,
    argv: list[str],
    resume: bool = False,
) -> Path:
    if (proteins is None) == (assembly is None):
        raise ValueError("exactly one of proteins or assembly must be provided")
    if gff is not None and proteins is None:
        raise ValueError("--gff can only be used with --proteins")
    if min_length < 1 or max_length < min_length:
        raise ValueError("lengths must satisfy 1 <= min_length <= max_length")
    if stride < 1:
        raise ValueError("stride must be at least 1")
    if min_orf_aa < 1:
        raise ValueError("min_orf_aa must be at least 1")
    normalized_modes = normalize_cleavage_modes(cleavage_modes) if strategy == "cleavage" else ()
    input_path = proteins or assembly
    assert input_path is not None
    prefix = input_prefix(input_path, sample_id)
    if output.exists():
        if resume:
            _verify_complete_resume(
                output=output,
                prefix=prefix,
                input_path=input_path,
                input_type="faa" if proteins else "fna",
                gff=gff,
                strategy=strategy,
                min_length=min_length,
                max_length=max_length,
                stride=stride,
                cleavage_modes=cleavage_modes,
                min_orf_aa=min_orf_aa,
            )
            return output
        raise FileExistsError(f"output already exists: {output}")
    lock_path, lock_token = _acquire_generation_lock(output)
    temp = output.parent / f".{output.name}.incomplete.{uuid.uuid4().hex}"
    start_time = datetime.now(timezone.utc).isoformat()
    log_path = temp / f"{prefix}.run.log"
    log_handle = None
    database: sqlite3.Connection | None = None

    def log(message: str) -> None:
        assert log_handle is not None
        timestamp = datetime.now(timezone.utc).isoformat()
        log_handle.write(f"{timestamp}\t{message}\n")
        log_handle.flush()

    try:
        if output.exists():
            raise FileExistsError(f"output already exists: {output}")
        temp.mkdir(parents=True, exist_ok=False)
        log_handle = log_path.open("w", encoding="utf-8")
        log("run_started")
        input_hash = sha256_file(input_path)
        input_audit = InputAudit()
        config = {
            "schema_version": SCHEMA_VERSION,
            "input": {
                "type": "faa" if proteins else "fna",
                "path": str(input_path),
                "sha256": input_hash,
                "size_bytes": input_path.stat().st_size,
                "audit": None,
                "gff": str(gff) if gff else None,
                "gff_sha256": sha256_file(gff) if gff else None,
            },
            "strategy": {
                "name": strategy,
                "min_length": min_length,
                "max_length": max_length,
                "stride": stride if strategy == "windows" else None,
                "cleavage_modes": list(normalized_modes),
            },
            "orf_calling": {
                "engine": "pyrodigal" if assembly else None,
                "version": pyrodigal.__version__ if assembly else None,
                "mode": "meta" if assembly else None,
                "min_protein_aa": min_orf_aa if assembly else None,
                "min_gene_nt": min_orf_aa * 3 + 3 if assembly else None,
                "closed": False if assembly else None,
                "max_overlap": 0 if assembly else None,
            },
            "normalization": {
                "terminal_stop": "remove",
                "allowed_alphabet": "canonical_20",
                "case": "upper",
                "peptide_identity": "sha256_exact_sequence",
            },
            "compression": {
                "format": "gzip",
                "compresslevel": GZIP_COMPRESSLEVEL,
                "embedded_filename": "",
                "mtime": 0,
            },
            "runtime": {
                "python": sys.version.split()[0],
                "pyrodigal": pyrodigal.__version__,
                "pyyaml": yaml.__version__,
            },
            "code_identity": semantic_code_identity(),
        }
        (temp / f"{prefix}.command.txt").write_text("genotopep " + shlex.join(argv) + "\n", encoding="utf-8")
        (temp / f"{prefix}.run-config.yaml").write_text(yaml.safe_dump(config, sort_keys=False), encoding="utf-8")

        db_path = temp / ".sequence_master.sqlite3"
        database = sqlite3.connect(db_path)
        _initialize_sequence_database(database)
        source_count = 0
        occurrences_count = 0
        exclusions_count = 0
        exclusion_groups_count = 0
        tsv_path = temp / f"{prefix}.{strategy}.peptide_occurrences.tsv.gz"
        exclusions_path = temp / f"{prefix}.{strategy}.exclusions.tsv.gz"
        with ExitStack() as stack:
            if proteins:
                sources = _faa_sources(proteins, gff, input_audit)
            else:
                assert assembly is not None
                write_orf = stack.enter_context(_orf_output_sink(temp, prefix))
                sources = _assembly_sources(
                    assembly, min_orf_aa, write_orf, input_audit
                )
            occurrence_handle = stack.enter_context(deterministic_gzip_text(tsv_path))
            exclusion_handle = stack.enter_context(deterministic_gzip_text(exclusions_path))
            occurrence_writer = csv.writer(
                occurrence_handle, delimiter="\t", lineterminator="\n"
            )
            exclusion_writer = csv.writer(
                exclusion_handle, delimiter="\t", lineterminator="\n"
            )
            occurrence_writer.writerow(OCCURRENCE_FIELDS)
            exclusion_writer.writerow(EXCLUSION_FIELDS)
            for source in sources:
                source_count += 1
                source_exclusions = 0
                for occurrence in _occurrences(source, strategy, min_length, max_length, stride, normalized_modes):
                    if not occurrence.sequence or not set(occurrence.sequence) <= CANONICAL_AA:
                        source_exclusions += 1
                        exclusions_count += 1
                        continue
                    pid = peptide_id(occurrence.sequence)
                    database.execute(
                        "INSERT OR IGNORE INTO peptides (sequence) VALUES (?)",
                        (occurrence.sequence,),
                    )
                    genomic_start = genomic_end = None
                    if source.gff_feature is not None:
                        genomic_start, genomic_end = map_peptide_to_genome(source.gff_feature, occurrence.start, occurrence.end)
                    occurrence_writer.writerow((
                        pid,
                        occurrence.sequence,
                        len(occurrence.sequence),
                        occurrence.strategy,
                        source.source_input_type,
                        source.id,
                        source.id,
                        source.header,
                        len(source.sequence),
                        occurrence.start,
                        occurrence.end,
                        "protein_and_genomic" if source.contig_id else "protein_only",
                        source.contig_id,
                        source.gene_start,
                        source.gene_end,
                        source.strand,
                        genomic_start,
                        genomic_end,
                        occurrence.window_length,
                        occurrence.stride,
                        ",".join(occurrence.cleavage_modes),
                        occurrence.elementary_fragment_count,
                        occurrence.internal_boundaries_joined,
                        source.orf_caller,
                        source.orf_caller_version,
                        source.min_gene_nt,
                    ))
                    occurrences_count += 1
                if source_exclusions:
                    noncanonical = [
                        (index, residue)
                        for index, residue in enumerate(source.sequence, start=1)
                        if residue not in CANONICAL_AA
                    ]
                    exclusion_writer.writerow((
                        source.source_input_type,
                        source.id,
                        source.id,
                        source.header,
                        len(source.sequence),
                        strategy,
                        "noncanonical_amino_acid",
                        source_exclusions,
                        ",".join(str(index) for index, _ in noncanonical),
                        ",".join(residue for _, residue in noncanonical),
                    ))
                    exclusion_groups_count += 1
        log(f"source_proteins={source_count}")
        config["input"]["audit"] = asdict(input_audit)
        (temp / f"{prefix}.run-config.yaml").write_text(
            yaml.safe_dump(config, sort_keys=False), encoding="utf-8"
        )
        database.commit()
        unique_count = database.execute("SELECT COUNT(*) FROM peptides").fetchone()[0]
        faa_path = temp / f"{prefix}.{strategy}.peptides.faa.gz"
        with deterministic_gzip_text(faa_path) as faa_handle:
            for (sequence,) in database.execute(
                "SELECT sequence FROM peptides ORDER BY sequence COLLATE BINARY"
            ):
                faa_handle.write(f">{peptide_id(sequence)}\n{sequence}\n")
        database.close()
        database = None
        db_path.unlink()

        counts = {
            "unique_peptides": unique_count,
            "occurrences": occurrences_count,
            "exclusions": exclusions_count,
            "exclusion_groups": exclusion_groups_count,
        }
        log(f"counts={json.dumps(counts, sort_keys=True)}")
        log("run_complete")
        log_handle.close()
        end_time = datetime.now(timezone.utc).isoformat()
        manifest_path = temp / f"{prefix}.manifest.json"
        payload_paths = _payload_paths(temp, prefix, strategy)
        payload_files = {
            role: {"filename": path.name, "sha256": sha256_file(path)}
            for role, path in payload_paths.items()
        }
        manifest = {
            "schema_version": SCHEMA_VERSION,
            "status": "complete",
            "genotopep_version": __version__,
            "started_at": start_time,
            "completed_at": end_time,
            "counts": counts,
            "config_file": f"{prefix}.run-config.yaml",
            "payload_files": payload_files,
            "payload_sha256": _combined_payload_sha256({
                role: entry["sha256"] for role, entry in payload_files.items()
            }),
            "outputs": sorted(path.name for path in temp.iterdir() if path.is_file() and not path.name.startswith(".")),
        }
        manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        checksum_path = temp / f"{prefix}.checksums.sha256"
        with checksum_path.open("w", encoding="utf-8") as checksum_handle:
            for path in sorted(temp.iterdir()):
                if path.is_file() and not path.name.startswith(".") and path != checksum_path:
                    checksum_handle.write(f"{sha256_file(path)}  {path.name}\n")
        output.parent.mkdir(parents=True, exist_ok=True)
        if output.exists():
            raise FileExistsError(f"output already exists: {output}")
        temp.rename(output)
        return output
    except Exception:
        if log_handle is not None and not log_handle.closed:
            try:
                log("run_failed")
            except OSError:
                pass
        raise
    finally:
        active_error = sys.exc_info()[1]
        try:
            try:
                if database is not None:
                    database.close()
            finally:
                try:
                    if log_handle is not None and not log_handle.closed:
                        log_handle.close()
                finally:
                    if temp.exists():
                        shutil.rmtree(temp)
        except BaseException as cleanup_error:
            if active_error is None:
                raise
            if hasattr(active_error, "add_note"):
                active_error.add_note(f"additional cleanup failure: {cleanup_error}")
        finally:
            _release_generation_lock(lock_path, lock_token)


@contextmanager
def _orf_output_sink(directory: Path, prefix: str) -> Iterator[Callable[[OrfRecord], None]]:
    faa = directory / f"{prefix}.orfs.faa.gz"
    fna = directory / f"{prefix}.orfs.fna.gz"
    gff = directory / f"{prefix}.orfs.gff3.gz"
    table = directory / f"{prefix}.orfs.tsv.gz"
    with deterministic_gzip_text(faa) as faa_handle, deterministic_gzip_text(fna) as fna_handle, deterministic_gzip_text(gff) as gff_handle, deterministic_gzip_text(table) as table_handle:
        gff_handle.write("##gff-version 3\n")
        orf_fields = [field.name for field in fields(OrfRecord)]
        writer = csv.writer(table_handle, delimiter="\t", lineterminator="\n")
        writer.writerow(orf_fields)

        def write(orf: OrfRecord) -> None:
            faa_handle.write(f">{orf.id}\n{orf.protein_sequence}\n")
            fna_handle.write(f">{orf.id}\n{orf.nucleotide_sequence}\n")
            attrs = f"ID={orf.id};protein_id={orf.id};partial={int(orf.partial_begin)}{int(orf.partial_end)}"
            gff_handle.write(f"{orf.contig_id}\tpyrodigal\tCDS\t{orf.start}\t{orf.end}\t.\t{orf.strand}\t0\t{attrs}\n")
            writer.writerow(tuple(getattr(orf, name) for name in orf_fields))

        yield write
