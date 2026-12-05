"""Configuration loading and project-wide constants."""
from __future__ import annotations

from pathlib import Path

import yaml

_PROJECT_ROOT = Path(__file__).resolve().parent.parent
_CONFIG_PATH = _PROJECT_ROOT / "configs" / "search_params.yaml"


def _load_config() -> dict:
    """Load search_params.yaml; return empty dict if file is missing."""
    if _CONFIG_PATH.exists():
        with _CONFIG_PATH.open("r", encoding="utf-8") as fh:
            return yaml.safe_load(fh) or {}
    return {}


_CONFIG = _load_config()

# ---------------------------------------------------------------------------
# Sentinel / output constants
# ---------------------------------------------------------------------------

MISSING_VALUE = "NA"

SUPPORTED_DB_EXTENSIONS = {".csv", ".tsv", ".txt", ".smi", ".smiles"}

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

# ---------------------------------------------------------------------------
# Column-name candidate lists (priority order, case-insensitive matching)
# ---------------------------------------------------------------------------

SMILES_COLUMN_CANDIDATES = (
    "molecular_smiles",
    "canonical_smiles",
    "smiles",
    "smi",
    "structure",
)

ID_COLUMN_CANDIDATES = ("id", "identifier", "hit_id", "compound_id", "name")

TARGET_COLUMN_CANDIDATES = ("target_uniprot_id", "target_id", "target")
