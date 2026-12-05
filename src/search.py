"""Similarity search: sequential and parallel implementations, plus worker helpers."""
from __future__ import annotations

import csv
import functools
import logging
import multiprocessing as mp
import sys
from pathlib import Path
from typing import Iterator, List, Optional, Sequence, Tuple

from src.config import RESULT_OUTPUT_COLUMNS
from src.models import DatabaseFileEntry, QueryEntry, SearchRecord, SerializedQueryEntry
from src.fingerprint import DataStructs, ensure_rdkit_available, molecule_to_fingerprint
from src.data_io import collect_database_files, iter_database_records
from src.utils import ensure_parent

try:
    from tqdm import tqdm as _tqdm_cls
except ImportError:  # pragma: no cover
    _tqdm_cls = None  # type: ignore[assignment]


def _tqdm_enabled() -> bool:
    return _tqdm_cls is not None and sys.stderr.isatty()


# ---------------------------------------------------------------------------
# Worker-process globals (populated by _worker_init)
# ---------------------------------------------------------------------------

_WORKER_QUERY_DATA: Optional[List[Tuple[str, str, str, object]]] = None


def _worker_init(serialized_entries: List[SerializedQueryEntry]) -> None:
    """Initialiser run once per worker process before any tasks execute."""
    global _WORKER_QUERY_DATA
    _WORKER_QUERY_DATA = [
        (
            e.target_uniprot_id,
            e.query_id,
            e.query_smiles,
            DataStructs.CreateFromBitString(e.fingerprint_text),
        )
        for e in serialized_entries
    ]
    csv.field_size_limit(10_000_000)
    logging.basicConfig(
        level=logging.WARNING,
        format="[%(asctime)s] [%(levelname)s] %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )


def _serialize_query_entry(entry: QueryEntry) -> SerializedQueryEntry:
    return SerializedQueryEntry(
        target_uniprot_id=entry.target_uniprot_id,
        query_id=entry.query_id,
        query_smiles=entry.query_smiles,
        fingerprint_text=DataStructs.BitVectToText(entry.fingerprint),
    )


def _search_file_worker(
    db_entry: DatabaseFileEntry,
    threshold: float,
    chunksize: int,
    explicit_smiles_col: str,
    explicit_id_col: str,
    explicit_target_col: str,
) -> Tuple[int, int, List[Tuple[str, ...]]]:
    """Worker task: search one database file and return all hit rows."""
    query_data = _WORKER_QUERY_DATA
    assert query_data is not None, "_WORKER_QUERY_DATA not initialised"
    query_fingerprints = [item[3] for item in query_data]

    records_scanned = 0
    rows: List[Tuple[str, ...]] = []

    logging.info("worker_scan_start file=%s", db_entry.file_path)

    for record in iter_database_records(
        db_file=db_entry.file_path,
        database_root=db_entry.root_path,
        chunksize=chunksize,
        explicit_smiles_col=explicit_smiles_col,
        explicit_id_col=explicit_id_col,
        explicit_target_col=explicit_target_col,
    ):
        records_scanned += 1
        fingerprint = molecule_to_fingerprint(record.hit_smiles)
        if fingerprint is None:
            continue

        scores = DataStructs.BulkTanimotoSimilarity(fingerprint, query_fingerprints)
        for idx_score, score in enumerate(scores):
            if score < threshold:
                continue
            rows.append(
                (
                    query_data[idx_score][0],
                    query_data[idx_score][1],
                    query_data[idx_score][2],
                    record.hit_id,
                    record.hit_smiles,
                    record.hit_target_uniprot_id,
                    f"{score:.4f}",
                    record.source_file,
                    record.source_database,
                )
            )

    logging.info(
        "worker_scan_end file=%s records=%d hits=%d",
        db_entry.file_path, records_scanned, len(rows),
    )
    return records_scanned, len(rows), rows


def _search_chunk_worker(
    chunk: List[SearchRecord],
    threshold: float,
) -> Tuple[int, List[Tuple[str, ...]]]:
    """Worker task: score a pre-read batch of SearchRecords."""
    query_data = _WORKER_QUERY_DATA
    assert query_data is not None, "_WORKER_QUERY_DATA not initialised"
    query_fingerprints = [item[3] for item in query_data]

    rows: List[Tuple[str, ...]] = []
    for record in chunk:
        fingerprint = molecule_to_fingerprint(record.hit_smiles)
        if fingerprint is None:
            continue
        scores = DataStructs.BulkTanimotoSimilarity(fingerprint, query_fingerprints)
        for idx_score, score in enumerate(scores):
            if score < threshold:
                continue
            rows.append(
                (
                    query_data[idx_score][0],
                    query_data[idx_score][1],
                    query_data[idx_score][2],
                    record.hit_id,
                    record.hit_smiles,
                    record.hit_target_uniprot_id,
                    f"{score:.4f}",
                    record.source_file,
                    record.source_database,
                )
            )
    return len(chunk), rows


# ---------------------------------------------------------------------------
# Sequential search
# ---------------------------------------------------------------------------

def run_similarity_search(
    query_entries: Sequence[QueryEntry],
    database_paths: Sequence[Path],
    output_path: Path,
    threshold: float,
    chunksize: int,
    explicit_smiles_col: str,
    explicit_id_col: str,
    explicit_target_col: str,
) -> Tuple[int, int]:
    ensure_rdkit_available()
    ensure_parent(output_path)
    db_entries = collect_database_files(database_paths)
    if not db_entries:
        raise FileNotFoundError(f"No supported database files found: {database_paths}")

    query_targets = [item.target_uniprot_id for item in query_entries]
    query_ids = [item.query_id for item in query_entries]
    query_smiles = [item.query_smiles for item in query_entries]
    query_fingerprints = [item.fingerprint for item in query_entries]

    total_records_scanned = 0
    total_hits = 0

    use_tqdm = _tqdm_enabled()

    def _make_tqdm(iterable, **kwargs):
        if use_tqdm:
            return _tqdm_cls(iterable, **kwargs)  # type: ignore[misc]
        return iterable

    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(RESULT_OUTPUT_COLUMNS)

        outer = _make_tqdm(db_entries, desc="Files", unit="file", dynamic_ncols=True)
        for index, db_entry in enumerate(outer, start=1):
            db_file = db_entry.file_path
            if use_tqdm:
                outer.set_postfix(file=db_file.name[:35])  # type: ignore[union-attr]
            file_records = 0
            file_hits = 0
            logging.info("db_scan_start index=%d total=%d file=%s", index, len(db_entries), db_file)

            inner = _make_tqdm(
                iter_database_records(
                    db_file=db_file,
                    database_root=db_entry.root_path,
                    chunksize=chunksize,
                    explicit_smiles_col=explicit_smiles_col,
                    explicit_id_col=explicit_id_col,
                    explicit_target_col=explicit_target_col,
                ),
                desc=f"  {db_file.name[:30]}",
                unit="rec",
                unit_scale=True,
                leave=False,
                dynamic_ncols=True,
                miniters=1000,
            )
            for record in inner:
                file_records += 1
                total_records_scanned += 1
                fingerprint = molecule_to_fingerprint(record.hit_smiles)
                if fingerprint is None:
                    continue

                scores = DataStructs.BulkTanimotoSimilarity(fingerprint, query_fingerprints)
                for idx_score, score in enumerate(scores):
                    if score < threshold:
                        continue
                    writer.writerow(
                        [
                            query_targets[idx_score],
                            query_ids[idx_score],
                            query_smiles[idx_score],
                            record.hit_id,
                            record.hit_smiles,
                            record.hit_target_uniprot_id,
                            f"{score:.4f}",
                            record.source_file,
                            record.source_database,
                        ]
                    )
                    file_hits += 1
                    total_hits += 1
                if use_tqdm:
                    inner.set_postfix(hits=file_hits)  # type: ignore[union-attr]
                elif chunksize > 0 and file_records % chunksize == 0:
                    logging.info(
                        "db_scan_progress file=%s records=%d hits=%d total_scanned=%d",
                        db_file.name, file_records, file_hits, total_records_scanned,
                    )
            if use_tqdm:
                inner.close()  # type: ignore[union-attr]

            logging.info("db_scan_end file=%s records=%d hits=%d", db_file, file_records, file_hits)

        if use_tqdm:
            outer.close()  # type: ignore[union-attr]

    return total_records_scanned, total_hits


# ---------------------------------------------------------------------------
# Parallel search
# ---------------------------------------------------------------------------

def run_similarity_search_parallel(
    query_entries: Sequence[QueryEntry],
    database_paths: Sequence[Path],
    output_path: Path,
    threshold: float,
    chunksize: int,
    explicit_smiles_col: str,
    explicit_id_col: str,
    explicit_target_col: str,
    workers: int,
    batch_size: int = 5000,
) -> Tuple[int, int]:
    """Multi-process similarity search.

    Strategy
    --------
    * Multiple DB files  → one task per file.
    * Single large file  → main process streams records and dispatches fixed-size
      batches to workers via ``pool.imap_unordered``.
    """
    ensure_rdkit_available()
    ensure_parent(output_path)
    db_entries = collect_database_files(database_paths)
    if not db_entries:
        raise FileNotFoundError(f"No supported database files found: {database_paths}")

    logging.info(
        "parallel_search_start workers=%d db_files=%d batch_size=%d",
        workers, len(db_entries), batch_size,
    )

    serialized_entries = [_serialize_query_entry(e) for e in query_entries]
    use_tqdm = _tqdm_enabled()

    total_records_scanned = 0
    total_hits = 0

    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(RESULT_OUTPUT_COLUMNS)

        with mp.Pool(
            processes=workers,
            initializer=_worker_init,
            initargs=(serialized_entries,),
        ) as pool:

            if len(db_entries) > 1:
                # Multiple files: one task per file
                task = functools.partial(
                    _search_file_worker,
                    threshold=threshold,
                    chunksize=chunksize,
                    explicit_smiles_col=explicit_smiles_col,
                    explicit_id_col=explicit_id_col,
                    explicit_target_col=explicit_target_col,
                )
                pbar = (
                    _tqdm_cls(total=len(db_entries), desc="Files",  # type: ignore[misc]
                              unit="file", dynamic_ncols=True)
                    if use_tqdm else None
                )
                try:
                    for index, (db_entry, result) in enumerate(
                        zip(db_entries, pool.imap(task, db_entries, chunksize=1)),
                        start=1,
                    ):
                        records_scanned, hits_count, rows = result
                        for row in rows:
                            writer.writerow(row)
                        total_records_scanned += records_scanned
                        total_hits += hits_count
                        if pbar is not None:
                            pbar.update(1)
                            pbar.set_postfix(
                                scanned=f"{total_records_scanned:,}",
                                hits=f"{total_hits:,}",
                                file=db_entry.file_path.name[:25],
                            )
                        logging.info(
                            "db_scan_done index=%d total=%d file=%s "
                            "records=%d hits=%d total_scanned=%d total_hits=%d",
                            index, len(db_entries), db_entry.file_path,
                            records_scanned, hits_count,
                            total_records_scanned, total_hits,
                        )
                finally:
                    if pbar is not None:
                        pbar.close()

            else:
                # Single large file: chunk-based dispatch
                db_entry = db_entries[0]
                logging.info(
                    "single_file_chunk_mode file=%s batch_size=%d",
                    db_entry.file_path, batch_size,
                )
                chunk_task = functools.partial(_search_chunk_worker, threshold=threshold)

                def _iter_chunks() -> Iterator[List[SearchRecord]]:
                    buf: List[SearchRecord] = []
                    for record in iter_database_records(
                        db_file=db_entry.file_path,
                        database_root=db_entry.root_path,
                        chunksize=chunksize,
                        explicit_smiles_col=explicit_smiles_col,
                        explicit_id_col=explicit_id_col,
                        explicit_target_col=explicit_target_col,
                    ):
                        buf.append(record)
                        if len(buf) >= batch_size:
                            yield buf
                            buf = []
                    if buf:
                        yield buf

                pbar = (
                    _tqdm_cls(desc="Records", unit="rec",  # type: ignore[misc]
                              unit_scale=True, dynamic_ncols=True)
                    if use_tqdm else None
                )
                try:
                    for chunk_scanned, rows in pool.imap_unordered(
                        chunk_task, _iter_chunks(), chunksize=1
                    ):
                        for row in rows:
                            writer.writerow(row)
                        total_records_scanned += chunk_scanned
                        total_hits += len(rows)
                        if pbar is not None:
                            pbar.update(chunk_scanned)
                            pbar.set_postfix(hits=f"{total_hits:,}")
                        elif total_records_scanned % (batch_size * 20) < batch_size:
                            logging.info(
                                "chunk_progress scanned=%d hits=%d",
                                total_records_scanned, total_hits,
                            )
                finally:
                    if pbar is not None:
                        pbar.close()
                logging.info(
                    "db_scan_done file=%s total_scanned=%d total_hits=%d",
                    db_entry.file_path, total_records_scanned, total_hits,
                )

    return total_records_scanned, total_hits
