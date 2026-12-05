"""Pure utility functions with no heavy external dependencies."""
from __future__ import annotations

import csv
import logging
from pathlib import Path
from typing import Iterator, Optional, Sequence, Tuple

import chardet

from src.config import MISSING_VALUE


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
    if not raw_targets:
        return ()

    if isinstance(raw_targets, list):
        raw_targets = ",".join(raw_targets)

    values = [normalize_value(item) for item in raw_targets.replace(" ", ",").split(",")]

    targets = tuple(item for item in values if item != MISSING_VALUE)

    return targets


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


def load_tabular_header(path: Path, delimiter: str, encoding: str) -> list:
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


def iter_dict_rows(path: Path, delimiter: str, encoding: str) -> Iterator[dict]:
    csv.field_size_limit(10_000_000)  # 10 MB, handles large SMILES fields
    with path.open("r", encoding=encoding, errors="replace", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        if reader.fieldnames is None:
            return
        for row in reader:
            yield row


def build_source_fields(root_path: Path, db_file: Path) -> Tuple[str, str]:
    if root_path.is_file():
        return db_file.name, root_path.stem
    relative = db_file.relative_to(root_path)
    source_file = f"{root_path.name}/{relative.as_posix()}"
    source_database = root_path.name
    return source_file, source_database
