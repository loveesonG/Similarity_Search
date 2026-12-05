#!/usr/bin/env python
# -*- coding: utf-8 -*-
'''
@ File    : fetch_ChEMBL.py
@ Time    : 2026/01/27 09:30:30
@ Author  : Wenyong Zhu
@ Version : 1.0.0
@ Desc    : Extract (target_uniprot_id, molecular_smiles) pairs from ChEMBL SQLite (ChEMBL 36).
'''

import os
import sqlite3
from typing import Iterable
import pandas as pd
from tqdm import tqdm
import csv


def _iter_rows_in_chunks(cur: sqlite3.Cursor, arraysize: int = 50000) -> Iterable[sqlite3.Row]:
    """Iterate cursor results in chunks to reduce memory usage."""
    while True:
        chunk = cur.fetchmany(arraysize)
        if not chunk:
            break
        for r in chunk:
            yield r


def extract_chembl_uniprot_smiles_tsv(
    db_path: str,
    out_tsv_path: str,
    arraysize: int = 50000,
    show_progress: bool = True,
) -> None:
    """
    Extract enriched (UniProt, SMILES) rows from ChEMBL 36 SQLite.

    Filters:
        - organism = 'Homo sapiens'
        - tax_id = 9606

    Output:
        - TSV file
        - Missing values replaced by '.'
    """

    con = sqlite3.connect(db_path)
    con.row_factory = sqlite3.Row

    con.execute("PRAGMA cache_size = -500000")
    con.execute("PRAGMA mmap_size = 268435456")
    con.execute("PRAGMA temp_store = MEMORY")
    con.execute("PRAGMA journal_mode = WAL")
    con.execute("PRAGMA synchronous = NORMAL")

    cur = con.cursor()

    # ---- Aggregated subqueries ----
    # SQLite limitation: GROUP_CONCAT(DISTINCT x, ';') is NOT allowed.
    # Workaround: DISTINCT in inner SELECT, then GROUP_CONCAT(x, ';') in outer SELECT.

    gene_syn_subq = """
        SELECT
            component_id,
            GROUP_CONCAT(component_synonym, ';') AS component_synonym
        FROM (
            SELECT DISTINCT component_id, component_synonym
            FROM component_synonyms
            WHERE syn_type LIKE 'GENE_SYMBOL%'
              AND component_synonym IS NOT NULL
              AND TRIM(component_synonym) <> ''
        )
        GROUP BY component_id
    """

    protclass_subq = """
        SELECT
            component_id,
            GROUP_CONCAT(protein_class_synonym, ';') AS protein_class_synonym
        FROM (
            SELECT DISTINCT
                cc.component_id AS component_id,
                pcs.protein_class_synonym AS protein_class_synonym
            FROM component_class cc
            JOIN protein_class_synonyms pcs
              ON cc.protein_class_id = pcs.protein_class_id
            WHERE pcs.protein_class_synonym IS NOT NULL
              AND TRIM(pcs.protein_class_synonym) <> ''
        )
        GROUP BY component_id
    """

    indication_subq = """
        SELECT
            molregno,
            GROUP_CONCAT(mesh_id, ';') AS mesh_id,
            GROUP_CONCAT(efo_id, ';')  AS efo_id
        FROM (
            SELECT DISTINCT molregno, mesh_id, efo_id
            FROM drug_indication
        )
        GROUP BY molregno
    """

    mech_subq = """
        SELECT
            molregno,
            tid,
            GROUP_CONCAT(action_type, ';') AS mechanism_action_type
        FROM (
            SELECT DISTINCT molregno, tid, action_type
            FROM drug_mechanism
            WHERE action_type IS NOT NULL
              AND TRIM(action_type) <> ''
        )
        GROUP BY molregno, tid
    """

    # ---- Main SQL query ----
    sql = f"""
        WITH
        gene_syn AS ({gene_syn_subq}),
        protclass AS ({protclass_subq}),
        indication AS ({indication_subq}),
        mech AS ({mech_subq})

        SELECT
            cs.accession              AS target_uniprot_id,
            cstr.canonical_smiles     AS molecular_smiles,

            td.chembl_id              AS target_chembl_id,
            td.pref_name              AS target_pref_name,
            td.target_type,

            cs.component_type,
            gene_syn.component_synonym,

            a.standard_type,
            a.standard_relation,
            a.standard_value,
            a.standard_units,
            a.standard_flag,
            a.pchembl_value,
            a.action_type             AS activity_action_type,

            ass.assay_id,
            ass.chembl_id             AS assay_chembl_id,
            ass.confidence_score,
            ass.curated_by,

            cd.cell_name,
            cd.cell_source_tissue,

            md.chembl_id,
            md.max_phase,
            md.molecule_type,

            cstr.standard_inchi_key,

            d.doi,

            mech.mechanism_action_type,
            indication.efo_id,
            indication.mesh_id,

            cp.mw_freebase,
            cp.alogp,
            cp.hba,
            cp.hbd,
            cp.psa,
            cp.rtb,
            cp.ro3_pass,
            cp.num_ro5_violations,
            cp.full_mwt,
            cp.aromatic_rings,
            cp.heavy_atoms,
            cp.qed_weighted,
            cp.full_molformula,
            cp.np_likeness_score

        FROM activities a
        JOIN assays ass
          ON a.assay_id = ass.assay_id
        JOIN target_dictionary td
          ON ass.tid = td.tid
        JOIN target_components tc
          ON td.tid = tc.tid
        JOIN component_sequences cs
          ON tc.component_id = cs.component_id
        JOIN compound_structures cstr
          ON a.molregno = cstr.molregno
        JOIN molecule_dictionary md
          ON a.molregno = md.molregno

        LEFT JOIN docs d
          ON a.doc_id = d.doc_id
        LEFT JOIN cell_dictionary cd
          ON ass.cell_id = cd.cell_id
        LEFT JOIN compound_properties cp
          ON a.molregno = cp.molregno

        LEFT JOIN gene_syn
          ON cs.component_id = gene_syn.component_id
        LEFT JOIN protclass
          ON cs.component_id = protclass.component_id
        LEFT JOIN indication
          ON a.molregno = indication.molregno
        LEFT JOIN mech
          ON a.molregno = mech.molregno AND td.tid = mech.tid

        WHERE td.organism = 'Homo sapiens'
          AND td.tax_id = 9606
          AND cs.accession IS NOT NULL
          AND cstr.canonical_smiles IS NOT NULL
    """

    cur.execute(sql)

    # Get column names
    columns = [description[0] for description in cur.description]

    # Lock the first two columns
    front_cols = ["target_uniprot_id", "molecular_smiles"]
    other_cols = [c for c in columns if c not in front_cols]
    ordered_columns = front_cols + other_cols

    # Prepare output file
    os.makedirs(os.path.dirname(out_tsv_path) or ".", exist_ok=True)

    pbar = tqdm(desc="Extracting ChEMBL rows", unit="rows", disable=not show_progress) if show_progress else None

    # Use csv.writer to stream write TSV file
    with open(out_tsv_path, 'w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f, delimiter='\t')
        # Write header
        writer.writerow(ordered_columns)

        for r in _iter_rows_in_chunks(cur, arraysize):
            row_dict = dict(r)
            # Reorder values according to specified order
            row_values = []
            for col in ordered_columns:
                value = row_dict.get(col)
                # Replace None values with '.'
                row_values.append(value if value is not None else ".")

            # Write current row
            writer.writerow(row_values)

            if pbar is not None:
                pbar.update(1)

    if pbar is not None:
        pbar.close()

    con.close()


if __name__ == "__main__":
    db_path = "./data/ChEMBL/chembl_36.db"
    out_tsv = "./chembl_uniprot_smiles.tsv"

    # print(f"Input database: {db_path}")
    # print(f"Output file: {out_tsv}")

    # ====== Main logic ======
    if not os.path.exists(db_path):
        raise FileNotFoundError(
            f"DB not found at: {db_path}\n"
        )

    print("Starting data extraction...")

    extract_chembl_uniprot_smiles_tsv(
        db_path=db_path,
        out_tsv_path=out_tsv,
        arraysize=50000,
        show_progress=True,
    )

    print(f"Completed. Saved TSV to: {out_tsv}")
