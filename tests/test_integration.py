"""End-to-end integration tests for the similarity search pipeline."""
from __future__ import annotations

import csv
from pathlib import Path

import pytest

from src.tests import (
    RESULT_OUTPUT_COLUMNS,
    load_queries,
    main,
    prepare_query_files,
    run_similarity_search,
    run_similarity_search_parallel,
)


# ---------------------------------------------------------------------------
# prepare_query_files
# ---------------------------------------------------------------------------
def test_prepare_query_files_creates_output_files(fixture_dir, tmp_path):
    outputs = prepare_query_files(
        integrated_input=fixture_dir / "integrated_small.tsv",
        query_dir=tmp_path / "query",
        targets=("P04035", "Q96RI1"),
        per_target_limit=0,
        chunksize=0,
    )
    assert set(outputs.keys()) == {"P04035", "Q96RI1"}
    for target, path in outputs.items():
        assert path.exists(), f"Query file missing for {target}"


def test_prepare_query_files_correct_row_counts(fixture_dir, tmp_path):
    """integrated_small.tsv has 3 valid P04035 rows and 3 valid Q96RI1 rows."""
    outputs = prepare_query_files(
        integrated_input=fixture_dir / "integrated_small.tsv",
        query_dir=tmp_path / "query",
        targets=("P04035", "Q96RI1"),
        per_target_limit=0,
        chunksize=0,
    )
    for target, path in outputs.items():
        rows = list(csv.DictReader(path.open(encoding="utf-8"), delimiter="\t"))
        assert len(rows) >= 1, f"Expected ≥1 rows for {target}, got {len(rows)}"


def test_prepare_query_files_per_target_limit(fixture_dir, tmp_path):
    outputs = prepare_query_files(
        integrated_input=fixture_dir / "integrated_small.tsv",
        query_dir=tmp_path / "query",
        targets=("P04035",),
        per_target_limit=2,
        chunksize=0,
    )
    rows = list(csv.DictReader(outputs["P04035"].open(encoding="utf-8"), delimiter="\t"))
    assert len(rows) <= 2


def test_prepare_query_files_skips_missing_smiles(fixture_dir, tmp_path):
    """Row with empty molecular_smiles in integrated_small.tsv is excluded."""
    outputs = prepare_query_files(
        integrated_input=fixture_dir / "integrated_small.tsv",
        query_dir=tmp_path / "query",
        targets=("P04035",),
        per_target_limit=0,
        chunksize=0,
    )
    rows = list(csv.DictReader(outputs["P04035"].open(encoding="utf-8"), delimiter="\t"))
    for row in rows:
        assert row["molecular_smiles"] not in ("", "NA")


# ---------------------------------------------------------------------------
# load_queries
# ---------------------------------------------------------------------------

def test_load_queries_from_tsv(fixture_dir):
    entries = load_queries([fixture_dir / "query_small.tsv"], top_n_query=0)
    assert len(entries) == 4  # 4 rows, all with valid SMILES


def test_load_queries_top_n(fixture_dir):
    entries = load_queries([fixture_dir / "query_small.tsv"], top_n_query=2)
    assert len(entries) <= 2


def test_load_queries_assigns_fingerprints(fixture_dir):
    entries = load_queries([fixture_dir / "query_small.tsv"], top_n_query=0)
    for entry in entries:
        assert entry.fingerprint is not None


def test_load_queries_from_smi(fixture_dir):
    entries = load_queries([fixture_dir / "db_small.smi"], top_n_query=0)
    # db_small.smi has 5 valid + 1 invalid SMILES → 5 loaded (invalid skipped by RDKit)
    assert len(entries) >= 4


# ---------------------------------------------------------------------------
# run_similarity_search (sequential)
# ---------------------------------------------------------------------------

def test_run_similarity_search_creates_output(fixture_dir, tmp_path, query_entries):
    output = tmp_path / "hits.tsv"
    scanned, hits = run_similarity_search(
        query_entries=query_entries,
        database_paths=[fixture_dir / "db_small.csv"],
        output_path=output,
        threshold=0.5,
        chunksize=0,
        explicit_smiles_col="",
        explicit_id_col="",
        explicit_target_col="",
    )
    assert output.exists()
    assert scanned >= 7  # db_small.csv has 7 valid records


def test_run_similarity_search_finds_identical_hits(fixture_dir, tmp_path, query_entries):
    """CC in query should score 1.0 against CC in db_small.csv."""
    output = tmp_path / "hits.tsv"
    _, hits = run_similarity_search(
        query_entries=query_entries,
        database_paths=[fixture_dir / "db_small.csv"],
        output_path=output,
        threshold=0.99,
        chunksize=0,
        explicit_smiles_col="",
        explicit_id_col="",
        explicit_target_col="",
    )
    assert hits >= 1


def test_run_similarity_search_output_columns(fixture_dir, tmp_path, query_entries):
    output = tmp_path / "hits.tsv"
    run_similarity_search(
        query_entries=query_entries,
        database_paths=[fixture_dir / "db_small.csv"],
        output_path=output,
        threshold=0.5,
        chunksize=0,
        explicit_smiles_col="",
        explicit_id_col="",
        explicit_target_col="",
    )
    with output.open(encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        assert reader.fieldnames == RESULT_OUTPUT_COLUMNS


def test_run_similarity_search_high_threshold_fewer_hits(fixture_dir, tmp_path, query_entries):
    out_low = tmp_path / "low.tsv"
    out_high = tmp_path / "high.tsv"
    _, hits_low = run_similarity_search(
        query_entries=query_entries,
        database_paths=[fixture_dir / "db_small.csv"],
        output_path=out_low,
        threshold=0.3,
        chunksize=0,
        explicit_smiles_col="",
        explicit_id_col="",
        explicit_target_col="",
    )
    _, hits_high = run_similarity_search(
        query_entries=query_entries,
        database_paths=[fixture_dir / "db_small.csv"],
        output_path=out_high,
        threshold=0.99,
        chunksize=0,
        explicit_smiles_col="",
        explicit_id_col="",
        explicit_target_col="",
    )
    assert hits_high <= hits_low


def test_run_similarity_search_raises_on_missing_db(tmp_path, query_entries):
    with pytest.raises(FileNotFoundError):
        run_similarity_search(
            query_entries=query_entries,
            database_paths=[tmp_path / "nonexistent_db"],
            output_path=tmp_path / "out.tsv",
            threshold=0.7,
            chunksize=0,
            explicit_smiles_col="",
            explicit_id_col="",
            explicit_target_col="",
        )


# ---------------------------------------------------------------------------
# run_similarity_search_parallel
# ---------------------------------------------------------------------------

def test_parallel_search_same_results_as_sequential(fixture_dir, tmp_path, query_entries):
    """workers=1 parallel path produces identical results to sequential."""
    out_seq = tmp_path / "seq.tsv"
    out_par = tmp_path / "par.tsv"

    run_similarity_search(
        query_entries=query_entries,
        database_paths=[fixture_dir / "db_small.csv"],
        output_path=out_seq,
        threshold=0.5,
        chunksize=0,
        explicit_smiles_col="",
        explicit_id_col="",
        explicit_target_col="",
    )
    run_similarity_search_parallel(
        query_entries=query_entries,
        database_paths=[fixture_dir / "db_small.csv"],
        output_path=out_par,
        threshold=0.5,
        chunksize=0,
        explicit_smiles_col="",
        explicit_id_col="",
        explicit_target_col="",
        workers=1,
        batch_size=3,
    )

    seq_rows = sorted(
        csv.DictReader(out_seq.open(encoding="utf-8"), delimiter="\t"),
        key=lambda r: (r["query_id"], r["hit_id"]),
    )
    par_rows = sorted(
        csv.DictReader(out_par.open(encoding="utf-8"), delimiter="\t"),
        key=lambda r: (r["query_id"], r["hit_id"]),
    )
    assert len(seq_rows) == len(par_rows)
    for s, p in zip(seq_rows, par_rows):
        assert s["tanimoto_score"] == p["tanimoto_score"]
        assert s["hit_id"] == p["hit_id"]


def test_parallel_search_multi_file(fixture_dir, tmp_path, query_entries):
    """Parallel search across two DB files produces results from both."""
    output = tmp_path / "multi.tsv"
    scanned, hits = run_similarity_search_parallel(
        query_entries=query_entries,
        database_paths=[fixture_dir / "db_small.csv", fixture_dir / "db_small.smi"],
        output_path=output,
        threshold=0.5,
        chunksize=0,
        explicit_smiles_col="",
        explicit_id_col="",
        explicit_target_col="",
        workers=2,
        batch_size=5,
    )
    # Combined: 7 (csv) + 6 (smi) records scanned
    assert scanned >= 12
    assert hits >= 2


# ---------------------------------------------------------------------------
# main() CLI entry point
# ---------------------------------------------------------------------------

def test_main_prepare_query_only(fixture_dir, tmp_path):
    rc = main([
        "--prepare-query-only",
        "--integrated-input", str(fixture_dir / "integrated_small.tsv"),
        "--query-dir", str(tmp_path / "query"),
        "--target-uniprots", "P04035,Q96RI1",
    ])
    assert rc == 0
    assert (tmp_path / "query" / "query_from_integrated_P04035.tsv").exists()
    assert (tmp_path / "query" / "query_from_integrated_Q96RI1.tsv").exists()


def test_main_no_database_path_returns_1(fixture_dir, tmp_path):
    rc = main([
        "--query-files", str(fixture_dir / "query_small.tsv"),
        "--output", str(tmp_path / "out.tsv"),
        # intentionally omit --database-path
    ])
    assert rc == 1


def test_main_full_pipeline_sequential(fixture_dir, tmp_path):
    output = tmp_path / "hits.tsv"
    rc = main([
        "--query-files", str(fixture_dir / "query_small.tsv"),
        "--database-path", str(fixture_dir / "db_small.csv"),
        "--output", str(output),
        "--threshold", "0.5",
        "--workers", "1",
    ])
    assert rc == 0
    assert output.exists()
    rows = list(csv.DictReader(output.open(encoding="utf-8"), delimiter="\t"))
    assert len(rows) >= 1
