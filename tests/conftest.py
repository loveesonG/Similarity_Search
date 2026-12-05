"""Shared pytest fixtures for the similarity-based-screening test suite."""
from __future__ import annotations

import sys
from pathlib import Path

# Make "src.tests" importable from any working directory
_PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

import pytest

from src.tests import (
    QueryEntry,
    molecule_to_fingerprint,
    MISSING_VALUE,
)


FIXTURE_DIR = Path(__file__).parent / "fixtures"


@pytest.fixture
def fixture_dir() -> Path:
    """Return the path to the tests/fixtures directory."""
    return FIXTURE_DIR


@pytest.fixture
def query_entries() -> list:
    """Two pre-built QueryEntry objects (ethane CC, benzene c1ccccc1)."""
    smiles_list = [
        ("P04035", "P04035_query_000001", "CC"),
        ("Q96RI1", "Q96RI1_query_000001", "c1ccccc1"),
    ]
    entries = []
    for target, qid, smi in smiles_list:
        fp = molecule_to_fingerprint(smi)
        assert fp is not None, f"Failed to fingerprint fixture SMILES: {smi}"
        entries.append(
            QueryEntry(
                target_uniprot_id=target,
                query_id=qid,
                query_smiles=smi,
                fingerprint=fp,
            )
        )
    return entries
