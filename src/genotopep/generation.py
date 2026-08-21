from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass


@dataclass(frozen=True)
class PeptideOccurrence:
    sequence: str
    start: int
    end: int
    strategy: str
    window_length: int | None = None
    stride: int | None = None
    cleavage_modes: tuple[str, ...] = ()
    elementary_fragment_count: int | None = None
    internal_boundaries_joined: int | None = None


def _validate_lengths(min_length: int, max_length: int) -> None:
    if min_length < 1 or max_length < min_length:
        raise ValueError("length range must satisfy 1 <= min_length <= max_length")


def generate_intact(
    sequence: str, *, min_length: int, max_length: int
) -> Iterator[PeptideOccurrence]:
    _validate_lengths(min_length, max_length)
    if min_length <= len(sequence) <= max_length:
        yield PeptideOccurrence(sequence, 1, len(sequence), "intact")


def generate_windows(
    sequence: str, *, min_length: int, max_length: int, stride: int = 1
) -> Iterator[PeptideOccurrence]:
    _validate_lengths(min_length, max_length)
    if stride < 1:
        raise ValueError("stride must be >= 1")
    for length in range(min_length, min(max_length, len(sequence)) + 1):
        for start0 in range(0, len(sequence) - length + 1, stride):
            end0 = start0 + length
            yield PeptideOccurrence(
                sequence[start0:end0],
                start0 + 1,
                end0,
                "windows",
                window_length=length,
                stride=stride,
            )


CLEAVAGE_MODES = ("trypsin", "chymotrypsin", "cnbr")


def normalize_cleavage_modes(modes: tuple[str, ...]) -> tuple[str, ...]:
    normalized = tuple(dict.fromkeys(mode.lower() for mode in modes))
    if not normalized:
        return CLEAVAGE_MODES
    unknown = set(normalized) - {*CLEAVAGE_MODES, "all"}
    if unknown:
        raise ValueError(f"unknown cleavage mode(s): {', '.join(sorted(unknown))}")
    if "all" in normalized:
        if len(normalized) != 1:
            raise ValueError("cleavage mode 'all' cannot be combined with other modes")
        return CLEAVAGE_MODES
    return tuple(mode for mode in CLEAVAGE_MODES if mode in normalized)


def cleavage_boundaries(sequence: str, modes: tuple[str, ...]) -> tuple[int, ...]:
    selected = normalize_cleavage_modes(modes)
    boundaries = {0, len(sequence)}
    for index, residue in enumerate(sequence, start=1):
        following = sequence[index] if index < len(sequence) else None
        if (
            "trypsin" in selected
            and residue in {"K", "R"}
            and following != "P"
        ):
            boundaries.add(index)
        if "chymotrypsin" in selected and (
            (residue in {"F", "Y"} and following != "P")
            or (residue == "W" and following not in {"M", "P"})
        ):
            boundaries.add(index)
        if "cnbr" in selected and residue == "M":
            boundaries.add(index)
    return tuple(sorted(boundaries))


def generate_cleavage(
    sequence: str,
    *,
    min_length: int,
    max_length: int,
    modes: tuple[str, ...] = ("all",),
) -> Iterator[PeptideOccurrence]:
    _validate_lengths(min_length, max_length)
    selected = normalize_cleavage_modes(modes)
    boundaries = cleavage_boundaries(sequence, selected)
    for left_index in range(len(boundaries) - 1):
        for right_index in range(left_index + 1, len(boundaries)):
            start0 = boundaries[left_index]
            end0 = boundaries[right_index]
            length = end0 - start0
            if length > max_length:
                break
            if length >= min_length:
                fragment_count = right_index - left_index
                yield PeptideOccurrence(
                    sequence[start0:end0],
                    start0 + 1,
                    end0,
                    "cleavage",
                    cleavage_modes=selected,
                    elementary_fragment_count=fragment_count,
                    internal_boundaries_joined=fragment_count - 1,
                )
