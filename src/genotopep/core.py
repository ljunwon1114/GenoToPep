from __future__ import annotations

import gzip
import hashlib
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import TextIO


@dataclass(frozen=True)
class FastaRecord:
    id: str
    description: str
    sequence: str


def _open_text(path: Path) -> TextIO:
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def read_fasta(path: str | Path) -> Iterator[FastaRecord]:
    path = Path(path)
    seen_ids: set[str] = set()

    def build_record(description: str, chunks: list[str]) -> FastaRecord:
        record_id = description.split()[0]
        if record_id in seen_ids:
            raise ValueError(f"Duplicate FASTA identifier {record_id!r} in {path}")
        seen_ids.add(record_id)
        return FastaRecord(record_id, description, "".join(chunks))

    with _open_text(path) as handle:
        description: str | None = None
        chunks: list[str] = []
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                raw_header = raw_line.rstrip("\r\n")
                if any(not character.isprintable() for character in raw_header):
                    raise ValueError(f"Control character in FASTA header in {path}")
                if description is not None:
                    yield build_record(description, chunks)
                description = line[1:].strip()
                if not description:
                    raise ValueError(f"Empty FASTA header in {path}")
                chunks = []
            else:
                if description is None:
                    raise ValueError(f"Sequence before FASTA header in {path}")
                chunks.append(line)
        if description is not None:
            yield build_record(description, chunks)


def peptide_id(sequence: str) -> str:
    return "sha256:" + hashlib.sha256(sequence.encode("ascii")).hexdigest()
