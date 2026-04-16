"""Similarity search pipeline v4.

Workflow:
1. Extract query compounds for P04035 and Q96RI1 from integrated input TSV.
2. Run similarity search against Database (recursive) and write TSV hits.
"""

from __future__ import annotations

import argparse
import csv
import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Sequence, Tuple

import chardet
try:
    from rdkit import Chem
    from rdkit import rdBase
    from rdkit.Chem import DataStructs
    from rdkit.Chem import rdFingerprintGenerator

    rdBase.DisableLog("rdApp.*")
    MORGAN_FINGERPRINT_GENERATOR = rdFingerprintGenerator.GetMorganGenerator(
        radius=2,
        fpSize=2048,
    )
    RDKIT_IMPORT_ERROR: Optional[Exception] = None
except Exception as exc:  # pragma: no cover - handled at runtime by ensure_rdkit_available
    Chem = None  # type: ignore[assignment]
    DataStructs = None  # type: ignore[assignment]
    MORGAN_FINGERPRINT_GENERATOR = None  # type: ignore[assignment]
    RDKIT_IMPORT_ERROR = exc

SUPPORTED_DB_EXTENSIONS = {".csv", ".tsv", ".txt", ".smi", ".smiles"}
QUERY_TARGET_DEFAULTS = ("P04035", "Q96RI1")
QUERY_OUTPUT_COLUMNS = [
    "target_uniprot_id",
    "molecular_smiles",
    "compound_name",
    "inchikey",
    "query_id",
]
RESULT_OUTPUT_COLUMNS = [
    "query_target_uniprot_id",
    "query_id",
    "query_smiles",
    "hit_id",
    "hit_smiles",
    "hit_target_uniprot_id",
    "tanimoto_score",
    "source_file",
    "source_database",
]
MISSING_VALUE = "NA"

SMILES_COLUMN_CANDIDATES = (
    "molecular_smiles",
    "canonical_smiles",
    "smiles",
    "smi",
    "structure",
)
ID_COLUMN_CANDIDATES = ("id", "identifier", "hit_id", "compound_id", "name")
TARGET_COLUMN_CANDIDATES = ("target_uniprot_id", "target_id", "target")


@dataclass(frozen=True)
class QueryEntry:
    target_uniprot_id: str
    query_id: str
    query_smiles: str
    fingerprint: DataStructs.ExplicitBitVect


@dataclass(frozen=True)
class SearchRecord:
    hit_id: str
    hit_smiles: str
    hit_target_uniprot_id: str
    source_file: str
    source_database: str


@dataclass(frozen=True)
class DatabaseFileEntry:
    root_path: Path
    file_path: Path


def ensure_rdkit_available() -> None:
    if RDKIT_IMPORT_ERROR is not None:
        raise ImportError(
            "RDKit is required for similarity search. Install dependencies via requirements.txt "
            f"(original error: {RDKIT_IMPORT_ERROR})"
        )


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "v4 pipeline: extract dual-target query from integrated TSV, then run "
            "similarity search against Database."
        )
    )
    parser.add_argument(
        "--integrated-input",
        default="Database/integrated_core_scored_20260324_160340.tsv",
        help="Input integrated TSV path.",
    )
    parser.add_argument(
        "--query-dir",
        default="Query",
        help="Directory for generated query TSV files.",
    )
    parser.add_argument(
        "--target-uniprots",
        default="P04035,Q96RI1",
        help="Comma-separated target UniProt IDs.",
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
            "Example: --database-path Database/coconut_csv-04-2026 Database/25Shanghai_Library/library1-MCE-BioActive"
        ),
    )
    parser.add_argument(
        "--output",
        default="Output/similarity_hits_P04035_Q96RI1.tsv",
        help="Output TSV path for hits.",
    )
    parser.add_argument(
        "--threshold",
        type=float,
        default=0.7,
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
        default=50000,
        help="Chunk size for tabular file streaming.",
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
        "--prepare-query-only",
        action="store_true",
        help="Only generate query files and exit.",
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Enable verbose logs.",
    )
    return parser.parse_args(argv)


def configure_logging(verbose: bool) -> None:
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        level=level,
        format="[%(asctime)s] [%(levelname)s] %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )


def normalize_value(value: object) -> str:
    if value is None:
        return MISSING_VALUE
    text = str(value).strip()
    if not text:
        return MISSING_VALUE
    if text.lower() in {"na", "n/a", "nan", "none", "null"}:
        return MISSING_VALUE
    return text


def detect_encoding(file_path: Path) -> str:
    try:
        with file_path.open("rb") as handle:
            raw = handle.read(200000)
        result = chardet.detect(raw)
        encoding = result.get("encoding") if result else None
        if encoding:
            return encoding
    except OSError:
        pass
    return "utf-8"


def parse_target_uniprots(raw_targets: str) -> Tuple[str, ...]:
    values = [normalize_value(item) for item in raw_targets.split(",")]
    targets = tuple(item for item in values if item != MISSING_VALUE)
    return targets or QUERY_TARGET_DEFAULTS


def ensure_parent(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)


def pick_column(
    columns: Sequence[str],
    explicit_name: Optional[str],
    candidates: Sequence[str],
) -> Optional[str]:
    lower_to_original = {col.lower(): col for col in columns}
    if explicit_name:
        explicit_lower = explicit_name.lower().strip()
        if explicit_lower in lower_to_original:
            return lower_to_original[explicit_lower]
    for candidate in candidates:
        candidate_lower = candidate.lower()
        if candidate_lower in lower_to_original:
            return lower_to_original[candidate_lower]
    return None


def load_tabular_header(path: Path, delimiter: str, encoding: str) -> List[str]:
    with path.open("r", encoding=encoding, errors="replace", newline="") as handle:
        reader = csv.reader(handle, delimiter=delimiter)
        header = next(reader, [])
    return [normalize_value(col) for col in header if normalize_value(col) != MISSING_VALUE]


def infer_delimiter(path: Path) -> str:
    if path.suffix.lower() == ".csv":
        return ","
    if path.suffix.lower() == ".txt":
        encoding = detect_encoding(path)
        try:
            with path.open("r", encoding=encoding, errors="replace") as handle:
                first_line = handle.readline()
            if first_line.count(",") > first_line.count("\t"):
                return ","
        except OSError:
            pass
    return "\t"


def iter_dict_rows(path: Path, delimiter: str, encoding: str) -> Iterator[dict[str, str]]:
    csv.field_size_limit(10_000_000)  # 10MB, handles large SMILES fields
    with path.open("r", encoding=encoding, errors="replace", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        if reader.fieldnames is None:
            return
        for row in reader:
            yield row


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
    done_targets: set[str] = set()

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


def molecule_to_fingerprint(smiles: str) -> Optional[DataStructs.ExplicitBitVect]:
    ensure_rdkit_available()
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    return MORGAN_FINGERPRINT_GENERATOR.GetFingerprint(mol)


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


def collect_database_files(database_paths: Sequence[Path]) -> List[DatabaseFileEntry]:
    files: List[DatabaseFileEntry] = []
    seen: set[Path] = set()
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


def build_source_fields(root_path: Path, db_file: Path) -> Tuple[str, str]:
    if root_path.is_file():
        return db_file.name, root_path.stem
    relative = db_file.relative_to(root_path)
    source_file = f"{root_path.name}/{relative.as_posix()}"
    source_database = root_path.name
    return source_file, source_database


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

    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(RESULT_OUTPUT_COLUMNS)

        for index, db_entry in enumerate(db_entries, start=1):
            db_file = db_entry.file_path
            file_records = 0
            file_hits = 0
            logging.info("db_scan_start index=%d total=%d file=%s", index, len(db_entries), db_file)

            for record in iter_database_records(
                db_file=db_file,
                database_root=db_entry.root_path,
                chunksize=chunksize,
                explicit_smiles_col=explicit_smiles_col,
                explicit_id_col=explicit_id_col,
                explicit_target_col=explicit_target_col,
            ):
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

            logging.info(
                "db_scan_end file=%s records=%d hits=%d",
                db_file,
                file_records,
                file_hits,
            )

    return total_records_scanned, total_hits


def resolve_query_files(args: argparse.Namespace) -> List[Path]:
    if args.query_files:
        files = [Path(path).resolve() for path in args.query_files]
        logging.info("query_mode=external files=%d", len(files))
        return files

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


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    configure_logging(args.verbose)

    query_files = resolve_query_files(args)
    if args.prepare_query_only:
        logging.info("prepare_query_only=true status=done")
        return 0

    if not args.database_path:
        logging.error("No database path is provided. Use --database-path to pass one or more paths.")
        return 1

    query_entries = load_queries(query_files, args.top_n_query)
    if not query_entries:
        logging.error("No valid query molecules loaded.")
        return 1

    database_paths = [Path(path).resolve() for path in args.database_path]
    output_path = Path(args.output).resolve()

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
    logging.info(
        "pipeline_done scanned_records=%d hits=%d output=%s",
        scanned,
        hits,
        output_path,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
