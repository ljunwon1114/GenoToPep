from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from . import __version__
from .pipeline import run_estimate, run_generation

ESTIMATE_STRATEGIES = ("all", "intact", "windows", "cleavage")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="genotopep")
    parser.add_argument("--version", action="version", version=f"genotopep {__version__}")
    commands = parser.add_subparsers(dest="command", required=True)
    generate = commands.add_parser("generate", help="generate peptide candidates")
    generate.add_argument("strategy", choices=("intact", "windows", "cleavage"))
    inputs = generate.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--proteins", type=Path, help="predicted protein FASTA (FAA)")
    inputs.add_argument("--assembly", type=Path, help="nucleotide assembly FASTA (FNA)")
    generate.add_argument("--gff", type=Path, help="optional GFF3 paired with --proteins")
    generate.add_argument("--min-length", type=int, default=10)
    generate.add_argument("--max-length", type=int, default=100)
    generate.add_argument("--stride", type=int)
    generate.add_argument(
        "--cleavage-mode",
        nargs="+",
        default=None,
        choices=("all", "trypsin", "chymotrypsin", "cnbr"),
    )
    generate.add_argument("--min-orf-aa", type=int, default=10)
    generate.add_argument("--sample-id")
    generate.add_argument("--resume", action="store_true", help="accept an identical checksum-verified complete run")
    generate.add_argument("--output", type=Path, required=True)
    estimate = commands.add_parser(
        "estimate",
        help="estimate exact peptide occurrence counts",
        description=(
            "Estimate reports exact occurrence counts for workload planning, including "
            "duplicate sequences generated from different proteins or coordinates. Each "
            "location-derived candidate is counted separately. The final unique peptide "
            "count is obtained during generation. Retained occurrences are an upper bound "
            "on unique peptides (unique peptides <= retained occurrences). "
            "Exclusion counts are occurrence-level; exclusion TSV row counts may be "
            "smaller because exclusions are aggregated by source, strategy, and reason."
        ),
    )
    estimate.add_argument(
        "strategies",
        nargs="*",
        metavar="{" + ",".join(ESTIMATE_STRATEGIES) + "}",
        help="strategies to estimate (default: all)",
    )
    estimate_inputs = estimate.add_mutually_exclusive_group(required=True)
    estimate_inputs.add_argument("--proteins", type=Path, help="predicted protein FASTA (FAA)")
    estimate_inputs.add_argument("--assembly", type=Path, help="nucleotide assembly FASTA (FNA)")
    estimate.add_argument("--gff", type=Path, help="optional GFF3 paired with --proteins")
    estimate.add_argument("--min-length", type=int, default=10)
    estimate.add_argument("--max-length", type=int, default=100)
    estimate.add_argument("--stride", type=int)
    estimate.add_argument(
        "--cleavage-mode",
        nargs="+",
        default=None,
        choices=("all", "trypsin", "chymotrypsin", "cnbr"),
    )
    estimate.add_argument("--min-orf-aa", type=int, default=10)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    actual_argv = list(argv) if argv is not None else sys.argv[1:]
    if args.command == "estimate":
        requested_strategies = args.strategies or ["all"]
        invalid_strategies = [
            strategy
            for strategy in requested_strategies
            if strategy not in ESTIMATE_STRATEGIES
        ]
        if invalid_strategies:
            parser.error(
                "invalid estimate strategy: " + ", ".join(invalid_strategies)
            )
        if "all" in requested_strategies and len(requested_strategies) != 1:
            parser.error("estimate strategy 'all' cannot be combined with individual strategies")
        strategies = (
            ("intact", "windows", "cleavage")
            if requested_strategies == ["all"]
            else tuple(dict.fromkeys(requested_strategies))
        )
        if "windows" not in strategies and args.stride is not None:
            parser.error("--stride is only valid when estimating the windows strategy")
        if "cleavage" not in strategies and args.cleavage_mode is not None:
            parser.error(
                "--cleavage-mode is only valid when estimating the cleavage strategy"
            )
        resolved_stride = args.stride if args.stride is not None else 1
        resolved_modes = tuple(args.cleavage_mode or ("all",))
        try:
            report = run_estimate(
                strategies=strategies,
                proteins=args.proteins,
                assembly=args.assembly,
                gff=args.gff,
                min_length=args.min_length,
                max_length=args.max_length,
                stride=resolved_stride,
                cleavage_modes=resolved_modes,
                min_orf_aa=args.min_orf_aa,
            )
        except (ValueError, FileExistsError, KeyError) as error:
            parser.error(str(error))
        print(json.dumps(report, indent=2))
        return 0
    if args.strategy != "windows" and args.stride is not None:
        parser.error("--stride is only valid for the windows strategy")
    if args.strategy != "cleavage" and args.cleavage_mode is not None:
        parser.error("--cleavage-mode is only valid for the cleavage strategy")
    resolved_stride = args.stride if args.stride is not None else 1
    resolved_modes = tuple(args.cleavage_mode or ("all",))
    try:
        run_generation(
            strategy=args.strategy,
            proteins=args.proteins,
            assembly=args.assembly,
            gff=args.gff,
            output=args.output,
            min_length=args.min_length,
            max_length=args.max_length,
            stride=resolved_stride,
            cleavage_modes=resolved_modes,
            min_orf_aa=args.min_orf_aa,
            sample_id=args.sample_id,
            argv=actual_argv,
            resume=args.resume,
        )
    except (ValueError, FileExistsError, KeyError) as error:
        parser.error(str(error))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
