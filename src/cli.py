"""CLI argument parsing, logging configuration, and query file resolution."""
from __future__ import annotations

import argparse
import logging
from pathlib import Path
from typing import List, Optional, Sequence

from src.config import _CONFIG
from src.data_io import prepare_query_files
from src.utils import parse_target_uniprots


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "v4.1 pipeline: extract dual-target query from integrated TSV, then run "
            "similarity search against database with multi-process parallelism."
        )
    )
    parser.add_argument(
        "--integrated-input",
        default=_CONFIG.get("paths", {}).get("integrated_input", "data/input/raw/integrated_core_scored_20260324.tsv"),
        help="Input integrated TSV path.",
    )
    parser.add_argument(
        "--query-dir",
        default=_CONFIG.get("paths", {}).get("query_dir", "data/input/processed"),
        help="Directory for generated query TSV files.",
    )
    parser.add_argument(
        "--target-uniprots",
        nargs="+",
        default=None,
        help="Comma or space-separated target UniProt IDs. Required if not using --query-files.",
    )
    parser.add_argument(
        "--query-files",
        nargs="+",
        default=None,
        help="External query files (.tsv/.csv/.smi/.smiles). If set, auto query extraction is skipped.",
    )
    parser.add_argument(
        "--database-path",
        nargs="+",
        default=None,
        help=(
            "One or more database paths (directory or file). "
            "Example: --database-path database/coconut_csv-04-2026 database/25Shanghai_Library/library1-MCE-BioActive"
        ),
    )
    parser.add_argument(
        "--output",
        default=_CONFIG.get("paths", {}).get("output", "outputs/similarity_hits_P04035_Q96RI1.tsv"),
        help="Output TSV path for hits.",
    )
    parser.add_argument(
        "--threshold",
        type=float,
        default=_CONFIG.get("threshold", 0.7),
        help="Tanimoto threshold (inclusive).",
    )
    parser.add_argument(
        "--top-n-query",
        type=int,
        default=0,
        help="Per-target query cap. 0 means no cap.",
    )
    parser.add_argument(
        "--chunksize",
        type=int,
        default=_CONFIG.get("chunksize", 50000),
        help="Chunk size for tabular file streaming / progress logging.",
    )
    parser.add_argument(
        "--db-smiles-col",
        default="",
        help="Optional explicit smiles column for DB tabular files.",
    )
    parser.add_argument(
        "--db-id-col",
        default="",
        help="Optional explicit ID column for DB tabular files.",
    )
    parser.add_argument(
        "--db-target-col",
        default="",
        help="Optional explicit target column for DB tabular files.",
    )
    parser.add_argument(
        "--prepare-query",
        action="store_true",
        help="Generate query files and exit.",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=None,
        help=(
            "Number of worker processes for parallel search "
            "(default: os.cpu_count()). Use --workers 1 for sequential mode."
        ),
    )
    parser.add_argument(
        "--batch-size",
        type=int,
        default=_CONFIG.get("batch_size", 10000),
        help=(
            "Records per parallel task when the database is a single large file "
            "(default: 10000)."
        ),
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Enable verbose logs.",
    )

    args = parser.parse_args(argv)

    if args.prepare_query:
        if not args.target_uniprots:
            parser.error(
                "Missing required argument: --target-uniprots.\n"
                "You must specify target UniProt IDs (e.g., --target-uniprots P04035 Q96RI1) "
                "when extracting queries from the integrated dataset."
            )
        else:
            if not args.query_files and not args.target_uniprots:
                parser.error(
                    "Missing query input for similarity search!\n"
                    "Please provide either:\n"
                    "  1. --query-files <path_to_tsv> (to use existing files)\n"
                    "  2. --target-uniprots <ID1> <ID2> (to extract dynamically)"
                )

    return args



def configure_logging(verbose: bool) -> None:
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        level=level,
        format="[%(asctime)s] [%(levelname)s] %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )


def resolve_query_files(args: argparse.Namespace) -> List[Path]:
    if args.query_files:
        files = [Path(path).resolve() for path in args.query_files]
        logging.info("query_mode=external files=%d", len(files))
        return files

    if args.target_uniprots:
        integrated_input = Path(args.integrated_input).resolve()
        query_dir = Path(args.query_dir).resolve()
        targets = parse_target_uniprots(args.target_uniprots)
        outputs = prepare_query_files(
            integrated_input=integrated_input,
            query_dir=query_dir,
            targets=targets,
            per_target_limit=args.top_n_query,
            chunksize=args.chunksize,
        )
        return [outputs[target] for target in targets]

    return []
