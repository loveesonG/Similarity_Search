"""Frozen dataclasses used throughout the pipeline."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, Any


@dataclass(frozen=True)
class QueryEntry:
    target_uniprot_id: str
    query_id: str
    query_smiles: str
    fingerprint: Any  # rdkit.DataStructs.ExplicitBitVect


@dataclass(frozen=True)
class SerializedQueryEntry:
    """Pickling-safe version of QueryEntry: fingerprint stored as a bit-string."""
    target_uniprot_id: str
    query_id: str
    query_smiles: str
    fingerprint_text: str  # DataStructs.BitVectToText(fp)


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
