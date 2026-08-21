from __future__ import annotations

import gzip
from dataclasses import dataclass
from pathlib import Path
from typing import TextIO
from urllib.parse import unquote


@dataclass(frozen=True)
class CdsFeature:
    contig_id: str
    start: int
    end: int
    strand: str
    phase: int
    attributes: dict[str, str]


def _open_text(path: Path) -> TextIO:
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def _parse_attributes(text: str) -> dict[str, str]:
    attributes: dict[str, str] = {}
    for field in text.split(";"):
        if not field:
            continue
        if "=" not in field:
            raise ValueError(f"invalid GFF3 attribute: {field}")
        key, value = field.split("=", 1)
        attributes[unquote(key)] = unquote(value)
    return attributes


def parse_gff3(path: str | Path) -> list[CdsFeature]:
    path = Path(path)
    features: list[CdsFeature] = []
    with _open_text(path) as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            columns = line.split("\t")
            if len(columns) != 9:
                raise ValueError(f"{path}:{line_number}: expected 9 GFF3 columns")
            if columns[2] != "CDS":
                continue
            strand = columns[6]
            if strand not in {"+", "-"}:
                raise ValueError(f"{path}:{line_number}: CDS strand must be + or -")
            phase = 0 if columns[7] == "." else int(columns[7])
            if phase not in {0, 1, 2}:
                raise ValueError(f"{path}:{line_number}: invalid CDS phase")
            features.append(
                CdsFeature(
                    contig_id=columns[0],
                    start=int(columns[3]),
                    end=int(columns[4]),
                    strand=strand,
                    phase=phase,
                    attributes=_parse_attributes(columns[8]),
                )
            )
    return features


def build_feature_index(features: list[CdsFeature]) -> dict[str, list[CdsFeature]]:
    index: dict[str, list[CdsFeature]] = {}
    for feature in features:
        identifiers: set[str] = set()
        for key in ("ID", "protein_id", "locus_tag", "Parent"):
            identifiers.update(identifier for identifier in feature.attributes.get(key, "").split(",") if identifier)
        for identifier in identifiers:
            index.setdefault(identifier, []).append(feature)
    return index


def resolve_protein_feature(
    protein_id: str,
    features: list[CdsFeature] | dict[str, list[CdsFeature]],
) -> CdsFeature:
    if isinstance(features, dict):
        matches = features.get(protein_id, [])
    else:
        matches = build_feature_index(features).get(protein_id, [])
    if not matches:
        raise KeyError(f"missing GFF3 CDS mapping for protein {protein_id!r}")
    if len(matches) > 1:
        raise ValueError(f"ambiguous GFF3 CDS mapping for protein {protein_id!r}")
    return matches[0]


def map_peptide_to_genome(
    feature: CdsFeature, peptide_start_aa: int, peptide_end_aa: int
) -> tuple[int, int]:
    if peptide_start_aa < 1 or peptide_end_aa < peptide_start_aa:
        raise ValueError("invalid 1-based inclusive peptide coordinates")
    if feature.strand == "+":
        coding_start = feature.start + feature.phase
        start = coding_start + 3 * (peptide_start_aa - 1)
        end = coding_start + 3 * peptide_end_aa - 1
    else:
        coding_end = feature.end - feature.phase
        start = coding_end - 3 * peptide_end_aa + 1
        end = coding_end - 3 * (peptide_start_aa - 1)
    if start < feature.start or end > feature.end:
        raise ValueError("peptide coordinates exceed CDS bounds")
    return start, end
