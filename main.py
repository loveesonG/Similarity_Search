"""Similarity search pipeline v1.1_root_level CLI entry point.

Orchestrates the two-stage pipeline:
  1. Query preparation  (src/data_io.prepare_query_files)
  2. Similarity search  (src/search.run_similarity_search[_parallel])

Default paths and tuning parameters live in configs/search_params.yaml;
CLI flags always take precedence.
"""
from __future__ import annotations

import logging
import os
from pathlib import Path
from typing import Optional, Sequence

from src.cli import configure_logging, parse_args, resolve_query_files
from src.data_io import load_queries
from src.search import run_similarity_search, run_similarity_search_parallel


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    configure_logging(args.verbose)

    query_files = resolve_query_files(args)
    if args.prepare_query:
        logging.info("prepare_query=true status=done")
        return 0

    if not args.database_path:
        logging.error("No database path provided. Use --database-path to pass one or more paths.")
        return 1

    query_entries = load_queries(query_files, args.top_n_query)
    if not query_entries:
        logging.error("No valid query molecules loaded.")
        return 1

    database_paths = [Path(path).resolve() for path in args.database_path]
    output_path = Path(args.output).resolve()

    workers = args.workers if args.workers is not None else (os.cpu_count() or 1)
    logging.info("workers=%d", workers)

    if workers == 1:
        scanned, hits = run_similarity_search(
            query_entries=query_entries,
            database_paths=database_paths,
            output_path=output_path,
            threshold=args.threshold,
            chunksize=args.chunksize,
            explicit_smiles_col=args.db_smiles_col,
            explicit_id_col=args.db_id_col,
            explicit_target_col=args.db_target_col,
        )
    else:
        scanned, hits = run_similarity_search_parallel(
            query_entries=query_entries,
            database_paths=database_paths,
            output_path=output_path,
            threshold=args.threshold,
            chunksize=args.chunksize,
            explicit_smiles_col=args.db_smiles_col,
            explicit_id_col=args.db_id_col,
            explicit_target_col=args.db_target_col,
            workers=workers,
            batch_size=args.batch_size,
        )

    logging.info(
        "pipeline_done scanned_records=%d hits=%d output=%s",
        scanned,
        hits,
        output_path,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
