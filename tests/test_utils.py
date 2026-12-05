"""Pure unit tests — no file I/O, no RDKit fingerprinting required."""
from __future__ import annotations

from pathlib import Path

import pytest

from src.tests import (
    MISSING_VALUE,
    QUERY_TARGET_DEFAULTS,
    SMILES_COLUMN_CANDIDATES,
    ID_COLUMN_CANDIDATES,
    _serialize_query_entry,
    _worker_init,
    build_source_fields,
    infer_delimiter,
    normalize_value,
    parse_target_uniprots,
    pick_column,
)


# ---------------------------------------------------------------------------
# normalize_value
# ---------------------------------------------------------------------------

def test_normalize_value_none():
    assert normalize_value(None) == MISSING_VALUE


def test_normalize_value_empty_string():
    assert normalize_value("") == MISSING_VALUE


def test_normalize_value_whitespace():
    assert normalize_value("   ") == MISSING_VALUE


@pytest.mark.parametrize("raw", ["na", "NA", "n/a", "N/A", "nan", "NaN", "none", "None", "null", "NULL"])
def test_normalize_value_na_variants(raw):
    assert normalize_value(raw) == MISSING_VALUE


def test_normalize_value_normal_string():
    assert normalize_value("hello") == "hello"


def test_normalize_value_integer_zero():
    assert normalize_value(0) == "0"


def test_normalize_value_strips_whitespace():
    assert normalize_value("  aspirin  ") == "aspirin"


# ---------------------------------------------------------------------------
# parse_target_uniprots
# ---------------------------------------------------------------------------

def test_parse_target_uniprots_two():
    result = parse_target_uniprots("P04035,Q96RI1")
    assert result == ("P04035", "Q96RI1")


def test_parse_target_uniprots_one():
    result = parse_target_uniprots("P04035")
    assert result == ("P04035",)


def test_parse_target_uniprots_empty_falls_back_to_defaults():
    assert parse_target_uniprots("") == QUERY_TARGET_DEFAULTS


def test_parse_target_uniprots_all_na_falls_back_to_defaults():
    assert parse_target_uniprots("NA,na,none") == QUERY_TARGET_DEFAULTS


def test_parse_target_uniprots_filters_na_entries():
    result = parse_target_uniprots("P04035,NA")
    assert result == ("P04035",)


# ---------------------------------------------------------------------------
# pick_column
# ---------------------------------------------------------------------------

def test_pick_column_exact_override():
    cols = ["SMILES", "hit_id", "target_uniprot_id"]
    result = pick_column(cols, "SMILES", SMILES_COLUMN_CANDIDATES)
    assert result == "SMILES"


def test_pick_column_case_insensitive_override():
    cols = ["Smiles", "hit_id"]
    result = pick_column(cols, "smiles", SMILES_COLUMN_CANDIDATES)
    assert result == "Smiles"


def test_pick_column_candidate_fallback():
    cols = ["hit_id", "canonical_smiles", "target"]
    result = pick_column(cols, None, SMILES_COLUMN_CANDIDATES)
    assert result == "canonical_smiles"


def test_pick_column_candidate_case_insensitive():
    cols = ["Hit_ID", "Canonical_SMILES"]
    result = pick_column(cols, None, ("canonical_smiles",))
    assert result == "Canonical_SMILES"


def test_pick_column_returns_none_when_no_match():
    cols = ["foo", "bar"]
    result = pick_column(cols, None, SMILES_COLUMN_CANDIDATES)
    assert result is None


def test_pick_column_explicit_not_found_falls_to_candidates():
    cols = ["smiles", "hit_id"]
    # explicit name not in columns → fall through to candidates
    result = pick_column(cols, "nonexistent_col", SMILES_COLUMN_CANDIDATES)
    assert result == "smiles"


# ---------------------------------------------------------------------------
# infer_delimiter
# ---------------------------------------------------------------------------

def test_infer_delimiter_csv(tmp_path):
    f = tmp_path / "data.csv"
    f.write_text("a,b,c\n1,2,3\n")
    assert infer_delimiter(f) == ","


def test_infer_delimiter_tsv(tmp_path):
    f = tmp_path / "data.tsv"
    f.write_text("a\tb\tc\n1\t2\t3\n")
    assert infer_delimiter(f) == "\t"


def test_infer_delimiter_smi(tmp_path):
    f = tmp_path / "data.smi"
    f.write_text("CC ethane\n")
    assert infer_delimiter(f) == "\t"


def test_infer_delimiter_txt_comma(tmp_path):
    f = tmp_path / "data.txt"
    f.write_text("a,b,c\n1,2,3\n")
    assert infer_delimiter(f) == ","


def test_infer_delimiter_txt_tab(tmp_path):
    f = tmp_path / "data.txt"
    f.write_text("a\tb\tc\n1\t2\t3\n")
    assert infer_delimiter(f) == "\t"


# ---------------------------------------------------------------------------
# build_source_fields
# ---------------------------------------------------------------------------

def test_build_source_fields_file_input(tmp_path):
    db_file = tmp_path / "db_small.csv"
    db_file.touch()
    src_file, src_db = build_source_fields(db_file, db_file)
    assert src_file == "db_small.csv"
    assert src_db == "db_small"


def test_build_source_fields_directory_input(tmp_path):
    root = tmp_path / "mydb"
    root.mkdir()
    sub = root / "subdir" / "compounds.csv"
    sub.parent.mkdir()
    sub.touch()
    src_file, src_db = build_source_fields(root, sub)
    assert src_db == "mydb"
    assert src_file == "mydb/subdir/compounds.csv"


# ---------------------------------------------------------------------------
# Fingerprint serialization round-trip
# ---------------------------------------------------------------------------

def test_serialize_query_entry_roundtrip(query_entries):
    """Serialised fingerprint reconstructed by _worker_init matches original."""
    from rdkit.Chem import DataStructs

    entry = query_entries[0]
    serialized = _serialize_query_entry(entry)

    # Simulate what _worker_init does
    _worker_init([serialized])

    from src.tests import _WORKER_QUERY_DATA
    assert _WORKER_QUERY_DATA is not None
    reconstructed_fp = _WORKER_QUERY_DATA[0][3]

    # Tanimoto of identical fingerprints must be 1.0
    score = DataStructs.TanimotoSimilarity(entry.fingerprint, reconstructed_fp)
    assert score == pytest.approx(1.0)
