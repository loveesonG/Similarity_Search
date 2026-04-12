"""Compatibility wrapper for legacy v3 CLI.

This script keeps the old argument style and maps it to similarity_search_v4.py.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Optional, Sequence

import similarity_search_v4


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Legacy v3 compatibility entry (delegates execution to v4 pipeline)."
    )
    parser.add_argument(
        "--query",
        "-q",
        default="Query/Query_TSV/merged_Q96RI1_compounds_deduplicated.tsv",
        help="Legacy query file (.smi/.csv/.tsv).",
    )
    parser.add_argument(
        "--db",
        "-d",
        nargs="+",
        default=["Database/23huawei_data_splits"],
        help="Legacy database directory/file path(s). Supports one or more paths.",
    )
    parser.add_argument(
        "--output",
        "-o",
        default="Results/final_result_v3.tsv",
        help="Output path (TSV recommended).",
    )
    parser.add_argument(
        "--threshold",
        "-t",
        type=float,
        default=0.7,
        help="Tanimoto threshold (inclusive).",
    )
    parser.add_argument(
        "--smiles-col",
        default="Smiles",
        help="Optional explicit smiles column in tabular DB files.",
    )
    parser.add_argument(
        "--id-col",
        default="Compound_ID",
        help="Optional explicit ID column in tabular DB files.",
    )
    parser.add_argument(
        "--target-col",
        default="",
        help="Optional explicit target column in tabular DB files.",
    )
    parser.add_argument(
        "--top-n-query",
        type=int,
        default=0,
        help="Legacy top N query limit.",
    )
    parser.add_argument(
        "--chunksize",
        type=int,
        default=50000,
        help="Chunk size for tabular DB streaming.",
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Enable verbose logs.",
    )
    return parser.parse_args(argv)


def build_v4_argv(args: argparse.Namespace) -> list[str]:
    output_path = Path(args.output)
    if output_path.suffix.lower() == ".csv":
        output_path = output_path.with_suffix(".tsv")

    argv = [
        "--query-files",
        str(Path(args.query)),
        "--database-path",
        *[str(Path(path)) for path in args.db],
        "--output",
        str(output_path),
        "--threshold",
        str(args.threshold),
        "--top-n-query",
        str(args.top_n_query),
        "--chunksize",
        str(args.chunksize),
    ]
    if args.smiles_col:
        argv.extend(["--db-smiles-col", args.smiles_col])
    if args.id_col:
        argv.extend(["--db-id-col", args.id_col])
    if args.target_col:
        argv.extend(["--db-target-col", args.target_col])
    if args.verbose:
        argv.append("--verbose")
    return argv


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    translated_argv = build_v4_argv(args)
    print("[INFO] similarity_search_v3 is in compatibility mode and delegates to similarity_search_v4.")
    return similarity_search_v4.main(translated_argv)


if __name__ == "__main__":
    raise SystemExit(main())
