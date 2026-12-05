"""File I/O: database record iterators, query loading, and query preparation."""
from __future__ import annotations

import csv
import logging
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Sequence

from src.config import (
    MISSING_VALUE,
    QUERY_OUTPUT_COLUMNS,
    SMILES_COLUMN_CANDIDATES,
    ID_COLUMN_CANDIDATES,
    TARGET_COLUMN_CANDIDATES,
    SUPPORTED_DB_EXTENSIONS,
)
from src.models import DatabaseFileEntry, QueryEntry, SearchRecord
from src.utils import (
    build_source_fields,
    detect_encoding,
    ensure_parent,
    infer_delimiter,
    iter_dict_rows,
    load_tabular_header,
    normalize_value,
    pick_column,
)
from src.fingerprint import ensure_rdkit_available, molecule_to_fingerprint

try:
    from rdkit import Chem
except Exception:  # pragma: no cover
    Chem = None  # type: ignore[assignment]


# ---------------------------------------------------------------------------
# Database record iterators
# ---------------------------------------------------------------------------

def iter_smi_records(
    db_file: Path,
    source_file: str,
    source_database: str,
) -> Iterator[SearchRecord]:
    with db_file.open("r", encoding="utf-8", errors="ignore") as handle:
        for row_index, line in enumerate(handle, start=1):
            line = line.strip()
            if not line:
                continue
            parts = line.split()
            smiles = normalize_value(parts[0]) if parts else MISSING_VALUE
            if smiles == MISSING_VALUE:
                continue
            hit_id = normalize_value(parts[1]) if len(parts) > 1 else f"{db_file.stem}_{row_index}"
            yield SearchRecord(
                hit_id=hit_id,
                hit_smiles=smiles,
                hit_target_uniprot_id=MISSING_VALUE,
                source_file=source_file,
                source_database=source_database,
            )


def iter_tabular_records(
    db_file: Path,
    source_file: str,
    source_database: str,
    chunksize: int,
    explicit_smiles_col: str,
    explicit_id_col: str,
    explicit_target_col: str,
) -> Iterator[SearchRecord]:
    delimiter = infer_delimiter(db_file)
    encoding = detect_encoding(db_file)
    columns = load_tabular_header(db_file, delimiter, encoding)

    smiles_col = pick_column(columns, explicit_smiles_col, SMILES_COLUMN_CANDIDATES)
    if smiles_col is None:
        logging.warning("skip_db_file_missing_smiles_column file=%s", db_file)
        return
    id_col = pick_column(columns, explicit_id_col, ID_COLUMN_CANDIDATES)
    target_col = pick_column(columns, explicit_target_col, TARGET_COLUMN_CANDIDATES)

    global_row_index = 0
    for row in iter_dict_rows(db_file, delimiter, encoding):
        global_row_index += 1
        smiles = normalize_value(row.get(smiles_col))
        if smiles == MISSING_VALUE:
            continue
        if id_col:
            hit_id = normalize_value(row.get(id_col))
            if hit_id == MISSING_VALUE:
                hit_id = f"{db_file.stem}_{global_row_index}"
        else:
            hit_id = f"{db_file.stem}_{global_row_index}"

        target_value = normalize_value(row.get(target_col)) if target_col else MISSING_VALUE

        yield SearchRecord(
            hit_id=hit_id,
            hit_smiles=smiles,
            hit_target_uniprot_id=target_value,
            source_file=source_file,
            source_database=source_database,
        )

        if chunksize > 0 and global_row_index % chunksize == 0:
            logging.debug("db_tabular_progress file=%s rows=%d", db_file, global_row_index)


def iter_database_records(
    db_file: Path,
    database_root: Path,
    chunksize: int,
    explicit_smiles_col: str,
    explicit_id_col: str,
    explicit_target_col: str,
) -> Iterator[SearchRecord]:
    source_file, source_database = build_source_fields(database_root, db_file)
    suffix = db_file.suffix.lower()
    if suffix in {".smi", ".smiles"}:
        yield from iter_smi_records(db_file, source_file, source_database)
        return
    if suffix in {".csv", ".tsv", ".txt"}:
        yield from iter_tabular_records(
            db_file=db_file,
            source_file=source_file,
            source_database=source_database,
            chunksize=chunksize,
            explicit_smiles_col=explicit_smiles_col,
            explicit_id_col=explicit_id_col,
            explicit_target_col=explicit_target_col,
        )


def collect_database_files(database_paths: Sequence[Path]) -> List[DatabaseFileEntry]:
    files: List[DatabaseFileEntry] = []
    seen: set = set()
    for root_path in database_paths:
        if not root_path.exists():
            logging.warning("database_path_not_found path=%s", root_path)
            continue
        if root_path.is_file():
            if root_path.suffix.lower() in SUPPORTED_DB_EXTENSIONS and root_path not in seen:
                files.append(DatabaseFileEntry(root_path=root_path, file_path=root_path))
                seen.add(root_path)
            continue
        for path in sorted(root_path.rglob("*")):
            if not path.is_file():
                continue
            if path.suffix.lower() not in SUPPORTED_DB_EXTENSIONS:
                continue
            if path in seen:
                continue
            files.append(DatabaseFileEntry(root_path=root_path, file_path=path))
            seen.add(path)
    return files


# ---------------------------------------------------------------------------
# Query loading
# ---------------------------------------------------------------------------

def load_queries(query_files: Sequence[Path], top_n_query: int) -> List[QueryEntry]:
    ensure_rdkit_available()
    queries: List[QueryEntry] = []
    for query_file in query_files:
        suffix = query_file.suffix.lower()
        if suffix in {".smi", ".smiles"}:
            supplier = Chem.SmilesMolSupplier(str(query_file), titleLine=False)
            local_counter = 0
            for mol in supplier:
                if mol is None:
                    continue
                smiles = normalize_value(Chem.MolToSmiles(mol))
                fingerprint = molecule_to_fingerprint(smiles)
                if fingerprint is None:
                    continue
                local_counter += 1
                query_id = f"{query_file.stem}_query_{local_counter:06d}"
                queries.append(
                    QueryEntry(
                        target_uniprot_id=MISSING_VALUE,
                        query_id=query_id,
                        query_smiles=smiles,
                        fingerprint=fingerprint,
                    )
                )
                if top_n_query > 0 and local_counter >= top_n_query:
                    break
            continue

        encoding = detect_encoding(query_file)
        delimiter = infer_delimiter(query_file)
        columns = load_tabular_header(query_file, delimiter, encoding)
        if not columns:
            continue

        smiles_col = pick_column(columns, None, SMILES_COLUMN_CANDIDATES)
        target_col = pick_column(columns, None, TARGET_COLUMN_CANDIDATES)
        query_id_col = pick_column(columns, None, ("query_id", "id", "compound_id"))

        if smiles_col is None:
            logging.warning("skip_query_file_missing_smiles_column file=%s", query_file)
            continue

        local_counter = 0
        for row in iter_dict_rows(query_file, delimiter, encoding):
            smiles = normalize_value(row.get(smiles_col))
            if smiles == MISSING_VALUE:
                continue
            fingerprint = molecule_to_fingerprint(smiles)
            if fingerprint is None:
                continue
            local_counter += 1
            query_id = (
                normalize_value(row.get(query_id_col))
                if query_id_col
                else f"{query_file.stem}_query_{local_counter:06d}"
            )
            target_value = (
                normalize_value(row.get(target_col))
                if target_col
                else MISSING_VALUE
            )
            queries.append(
                QueryEntry(
                    target_uniprot_id=target_value,
                    query_id=query_id,
                    query_smiles=smiles,
                    fingerprint=fingerprint,
                )
            )
            if top_n_query > 0 and local_counter >= top_n_query:
                break

    logging.info("query_loaded total=%d", len(queries))
    return queries


# ---------------------------------------------------------------------------
# Query preparation
# ---------------------------------------------------------------------------

def prepare_query_files(
    integrated_input: Path,
    query_dir: Path,
    targets: Sequence[str],
    per_target_limit: int,
    chunksize: int,
) -> Dict[str, Path]:
    query_dir.mkdir(parents=True, exist_ok=True)
    encoding = detect_encoding(integrated_input)
    target_set = set(targets)
    counters = {target: 0 for target in targets}
    done_targets: set = set()

    output_paths = {
        target: query_dir / f"query_from_integrated_{target}.tsv" for target in targets
    }
    writers: Dict[str, csv.writer] = {}
    handles = {}

    for target, output_path in output_paths.items():
        ensure_parent(output_path)
        handle = output_path.open("w", encoding="utf-8", newline="")
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(QUERY_OUTPUT_COLUMNS)
        handles[target] = handle
        writers[target] = writer

    try:
        header = load_tabular_header(integrated_input, delimiter="\t", encoding=encoding)
        for required_col in ("target_uniprot_id", "molecular_smiles"):
            if required_col not in [col.lower() for col in header]:
                raise ValueError(f"Missing required column: {required_col}")

        row_counter = 0
        for row in iter_dict_rows(integrated_input, delimiter="\t", encoding=encoding):
            row_counter += 1
            target = normalize_value(row.get("target_uniprot_id"))
            if target not in target_set:
                continue
            if per_target_limit > 0 and counters[target] >= per_target_limit:
                done_targets.add(target)
                continue

            smiles = normalize_value(row.get("molecular_smiles"))
            if smiles == MISSING_VALUE:
                continue

            counters[target] += 1
            query_id = f"{target}_query_{counters[target]:06d}"
            writers[target].writerow(
                [
                    target,
                    smiles,
                    normalize_value(row.get("compound_name")),
                    normalize_value(row.get("inchikey")),
                    query_id,
                ]
            )
            if per_target_limit > 0 and counters[target] >= per_target_limit:
                done_targets.add(target)

            if chunksize > 0 and row_counter % chunksize == 0:
                logging.debug("query_extract_progress rows=%d", row_counter)

            if per_target_limit > 0 and done_targets == target_set:
                break
    finally:
        for handle in handles.values():
            handle.close()

    for target in targets:
        logging.info("query_file_ready target=%s rows=%d", target, counters[target])

    return output_paths
