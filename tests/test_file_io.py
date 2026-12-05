"""File-based unit tests using fixture files in tests/fixtures/."""
from __future__ import annotations

from pathlib import Path

import pytest

from src.tests import (
    MISSING_VALUE,
    DatabaseFileEntry,
    collect_database_files,
    detect_encoding,
    iter_smi_records,
    iter_tabular_records,
    load_tabular_header,
)


# ---------------------------------------------------------------------------
# load_tabular_header
# ---------------------------------------------------------------------------

def test_load_tabular_header_tsv(fixture_dir):
    headers = load_tabular_header(
        fixture_dir / "query_small.tsv", delimiter="\t", encoding="utf-8"
    )
    assert "target_uniprot_id" in headers
    assert "molecular_smiles" in headers
    assert "query_id" in headers


def test_load_tabular_header_csv(fixture_dir):
    headers = load_tabular_header(
        fixture_dir / "db_small.csv", delimiter=",", encoding="utf-8"
    )
    assert "hit_id" in headers
    assert "SMILES" in headers


# ---------------------------------------------------------------------------
# detect_encoding
# ---------------------------------------------------------------------------

def test_detect_encoding_utf8(fixture_dir):
    enc = detect_encoding(fixture_dir / "db_unicode.tsv")
    assert enc.lower().replace("-", "") in {"utf8", "ascii"}


# ---------------------------------------------------------------------------
# iter_smi_records
# ---------------------------------------------------------------------------

def test_iter_smi_records_yields_records(fixture_dir):
    db_file = fixture_dir / "db_small.smi"
    records = list(iter_smi_records(db_file, source_file="db_small.smi", source_database="db_small"))
    # 6 non-empty lines, all have a SMILES token → 6 records
    assert len(records) == 6


def test_iter_smi_records_ids_assigned(fixture_dir):
    db_file = fixture_dir / "db_small.smi"
    records = list(iter_smi_records(db_file, source_file="db_small.smi", source_database="db_small"))
    ids = {r.hit_id for r in records}
    assert "ethane_db_1" in ids
    assert "benzene_db_1" in ids


def test_iter_smi_records_target_is_na(fixture_dir):
    db_file = fixture_dir / "db_small.smi"
    for record in iter_smi_records(db_file, source_file="db_small.smi", source_database="db_small"):
        assert record.hit_target_uniprot_id == MISSING_VALUE


def test_iter_smi_records_skips_blank_lines(tmp_path):
    smi = tmp_path / "blank.smi"
    smi.write_text("CC ethane\n\n\nc1ccccc1 benzene\n")
    records = list(iter_smi_records(smi, source_file="blank.smi", source_database="blank"))
    assert len(records) == 2


# ---------------------------------------------------------------------------
# iter_tabular_records
# ---------------------------------------------------------------------------

def test_iter_tabular_records_csv_yields_records(fixture_dir):
    db_file = fixture_dir / "db_small.csv"
    records = list(
        iter_tabular_records(
            db_file=db_file,
            source_file="db_small.csv",
            source_database="db_small",
            chunksize=0,
            explicit_smiles_col="",
            explicit_id_col="",
            explicit_target_col="",
        )
    )
    # 8 rows; row HIT008 has empty SMILES → skipped → 7 records
    assert len(records) == 7


def test_iter_tabular_records_smiles_values(fixture_dir):
    db_file = fixture_dir / "db_small.csv"
    records = list(
        iter_tabular_records(
            db_file=db_file,
            source_file="db_small.csv",
            source_database="db_small",
            chunksize=0,
            explicit_smiles_col="",
            explicit_id_col="",
            explicit_target_col="",
        )
    )
    smiles_set = {r.hit_smiles for r in records}
    assert "CC" in smiles_set
    assert "c1ccccc1" in smiles_set


def test_iter_tabular_records_explicit_smiles_col(fixture_dir):
    db_file = fixture_dir / "db_small.csv"
    records = list(
        iter_tabular_records(
            db_file=db_file,
            source_file="db_small.csv",
            source_database="db_small",
            chunksize=0,
            explicit_smiles_col="SMILES",
            explicit_id_col="hit_id",
            explicit_target_col="target_uniprot_id",
        )
    )
    assert len(records) == 7
    assert all(r.hit_id.startswith("HIT") for r in records)


def test_iter_tabular_records_missing_smiles_col_skips_file(tmp_path):
    # A file with no recognisable SMILES column → zero records yielded
    bad = tmp_path / "bad.tsv"
    bad.write_text("foo\tbar\n1\t2\n")
    records = list(
        iter_tabular_records(
            db_file=bad,
            source_file="bad.tsv",
            source_database="bad",
            chunksize=0,
            explicit_smiles_col="",
            explicit_id_col="",
            explicit_target_col="",
        )
    )
    assert records == []


# ---------------------------------------------------------------------------
# collect_database_files
# ---------------------------------------------------------------------------

def test_collect_database_files_single_file(fixture_dir):
    entries = collect_database_files([fixture_dir / "db_small.csv"])
    assert len(entries) == 1
    assert entries[0].file_path.name == "db_small.csv"


def test_collect_database_files_directory(fixture_dir):
    entries = collect_database_files([fixture_dir])
    # fixtures/ has: db_small.csv, db_small.smi, db_unicode.tsv,
    #                integrated_small.tsv, query_small.tsv  → 5 files
    assert len(entries) >= 4


def test_collect_database_files_nonexistent_path(tmp_path):
    entries = collect_database_files([tmp_path / "does_not_exist"])
    assert entries == []


def test_collect_database_files_no_duplicates(fixture_dir):
    # Passing the same path twice must not produce duplicate entries
    entries = collect_database_files([fixture_dir / "db_small.csv", fixture_dir / "db_small.csv"])
    assert len(entries) == 1
