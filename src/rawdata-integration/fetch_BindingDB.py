#!/usr/bin/env python
# -*- coding: utf-8 -*-
'''
@ File    : fetch_BindingDB.py
@ Time    : 2026/01/27 11:30:30
@ Author  : Wenyong Zhu
@ Version : 1.0.0
@ Desc    : Extract (UniProt accession, SMILES) pairs from BindingDB TSV (zipped).
'''

from __future__ import annotations

import os
import re
import zipfile
from typing import Dict, Iterable, List, Optional, Tuple
import csv

import pandas as pd
from tqdm import tqdm


# -------------------------
# UniProt normalization
# -------------------------

# Permissive "looks like accession" check; we additionally exclude underscores (entry names like PRGR_HUMAN)
_UNIPROT_LIKE_RE = re.compile(r"^[A-Z0-9]{6,10}$")


def _normalize_uniprot_id(raw: Optional[str]) -> Optional[str]:
    """
    Normalize various UniProt identifier formats into a clean candidate token.

    Examples:
        - "sp|P06401|PRGR_HUMAN" -> "P06401"
        - "tr|Q9XYZ1|ABC_HUMAN" -> "Q9XYZ1"
        - "P06401-2" -> "P06401" (drop isoform suffix)
        - "https://www.uniprot.org/uniprot/P06401" -> "P06401"
        - "UniProtKB:P06401" -> "P06401"

    Returns:
        uppercase token or None
    """
    if raw is None:
        return None
    s = str(raw).strip()
    if not s or s == ".":
        return None

    # Pipe-delimited: sp|P06401|ENTRY
    if "|" in s:
        parts = [p.strip() for p in s.split("|") if p.strip()]
        if len(parts) >= 2:
            s = parts[1]

    s = s.rstrip("/")

    # "prefix:P06401" -> take last
    if ":" in s:
        s = s.split(":")[-1].strip()

    # URL-like -> take last path segment
    if "/" in s and len(s) > 12:
        s = s.split("/")[-1].strip()

    # Drop isoform suffix if numeric: P06401-2 -> P06401
    if "-" in s:
        left, right = s.split("-", 1)
        if right.isdigit():
            s = left

    s = s.strip().upper()
    return s or None


def _is_uniprot_accession(token: Optional[str]) -> bool:
    """
    True only for UniProt accessions (NOT entry names like PRGR_HUMAN).
    Heuristics:
        - Must match [A-Z0-9]{6,10}
        - Must NOT contain underscore
    """
    if not token:
        return False
    if "_" in token:
        return False
    return _UNIPROT_LIKE_RE.match(token) is not None


def _extract_uniprot_accessions_from_row(row: Dict[str, str], uniprot_cols: List[str]) -> List[str]:
    """
    Collect and normalize UniProt accessions from a BindingDB row using selected UniProt columns.
    Returns unique list in first-seen order.
    """
    out: List[str] = []
    seen = set()

    for col in uniprot_cols:
        val = row.get(col)
        norm = _normalize_uniprot_id(val)
        if not _is_uniprot_accession(norm):
            continue
        if norm not in seen:
            seen.add(norm)
            out.append(norm)

    return out


# -------------------------
# BindingDB file handling
# -------------------------

def _guess_bindingdb_tsv_in_zip(zip_path: str) -> Optional[str]:
    """
    Return member name of the main TSV inside the zip if found, else None.
    Prefer files ending with .tsv or .txt and containing 'BindingDB_All' in name.
    """
    if not os.path.isfile(zip_path):
        return None

    with zipfile.ZipFile(zip_path, "r") as zf:
        names = zf.namelist()

    # Prefer exact-ish matches
    candidates = [n for n in names if n.lower().endswith((".tsv", ".txt"))]
    preferred = [n for n in candidates if "bindingdb_all" in n.lower()]
    if preferred:
        # choose shortest (often top-level)
        preferred.sort(key=lambda x: (x.count("/"), len(x)))
        return preferred[0]

    if candidates:
        candidates.sort(key=lambda x: (x.count("/"), len(x)))
        return candidates[0]

    return None


def _ensure_tsv_available(
    zip_path: str,
    extracted_tsv_path: Optional[str] = None,
    default_extracted_name: str = "BindingDB_All.tsv",
) -> str:
    """
    If extracted_tsv_path is provided and exists -> return it.
    Else if ./BindingDB_All.tsv exists -> return it.
    Else extract from zip -> return extracted file path (./BindingDB_All.tsv by default if present in zip).
    """
    # (A) user-provided TSV path
    if extracted_tsv_path and os.path.isfile(extracted_tsv_path):
        return extracted_tsv_path

    # (B) default extracted TSV in current working directory
    if os.path.isfile(default_extracted_name):
        return default_extracted_name

    # (C) extract from zip
    if not os.path.isfile(zip_path):
        raise FileNotFoundError(f"Zip not found: {zip_path}")

    member = _guess_bindingdb_tsv_in_zip(zip_path)
    if member is None:
        raise RuntimeError(f"No TSV-like file found inside zip: {zip_path}")

    with zipfile.ZipFile(zip_path, "r") as zf:
        # Extract to current directory (keep basename)
        out_name = os.path.basename(member)
        zf.extract(member, path=".")
        extracted_path = os.path.join(".", member)

        # If it extracted into subfolders, move/alias to basename for convenience
        if extracted_path != os.path.join(".", out_name):
            # ensure destination
            dst = os.path.join(".", out_name)
            os.makedirs(os.path.dirname(dst) or ".", exist_ok=True)
            # move file content
            with open(extracted_path, "rb") as rf, open(dst, "wb") as wf:
                wf.write(rf.read())
            # optional: keep original; not deleting to avoid surprises
            extracted_path = dst

    return extracted_path


def _detect_uniprot_columns(columns: List[str]) -> List[str]:
    """
    Detect columns that likely store UniProt accession IDs for target chains.
    BindingDB has many columns like:
        - "UniProt (SwissProt) Primary ID of Target Chain 1"
        - "UniProt (TrEMBL) Primary ID of Target Chain 1"
    We'll include any column that contains:
        - "UniProt" AND "Primary ID" AND "Target Chain"
    """
    out = []
    for c in columns:
        c_norm = c.lower()
        if ("uniprot" in c_norm) and ("primary id" in c_norm) and ("target chain" in c_norm):
            out.append(c)
    return out


def _safe_get(row: Dict[str, str], col: str) -> Optional[str]:
    v = row.get(col)
    if v is None:
        return None
    v = str(v).strip()
    if not v or v == ".":
        return None
    return v


# -------------------------
# Main extraction
# -------------------------

def extract_uniprot_smiles_tsv(
    zip_path: str,
    out_tsv_path: str,
    tsv_path: Optional[str] = None,
    chunksize: int = 10000,
    show_progress: bool = True,
) -> None:
    """
    Extract (target_uniprot_id, molecular_smiles) pairs from BindingDB.
    Expands many-to-many (one row may have multiple UniProt chain IDs).
    Writes TSV with missing values as ".".

    Output columns:
        - target_uniprot_id
        - molecular_smiles
        - plus selected BindingDB features (lightweight, useful QA fields)
    """
    in_tsv = _ensure_tsv_available(zip_path=zip_path, extracted_tsv_path=tsv_path)

    # Read header only to discover columns
    header_df = pd.read_csv(in_tsv, sep="\t", nrows=0, dtype=str)
    cols = list(header_df.columns)

    # Required columns
    smiles_col = "Ligand SMILES"
    if smiles_col not in cols:
        raise KeyError(f"Required column not found: {smiles_col}")

    uniprot_cols = _detect_uniprot_columns(cols)
    if not uniprot_cols:
        raise KeyError("No UniProt target-chain Primary ID columns detected in TSV header.")

    # Optional feature columns (keep modest; all as strings)
    feature_map = {
        "BindingDB Reactant_set_id": "bindingdb_reactant_set_id",
        "BindingDB MonomerID": "bindingdb_monomer_id",
        "BindingDB Ligand Name": "ligand_name",
        "Ligand InChI Key": "ligand_inchikey",
        "Target Name": "target_name",
        "Target Source Organism According to Curator or DataSource": "target_source_organism",
        "Ki (nM)": "ki_nm",
        "IC50 (nM)": "ic50_nm",
        "Kd (nM)": "kd_nm",
        "EC50 (nM)": "ec50_nm",
        "kon (M-1-s-1)": "kon_m_1_s_1",
        "koff (s-1)": "koff_s_1",
        "pH": "ph",
        "Temp (C)": "temp_c",
        "Article DOI": "article_doi",
        "PMID": "pmid",
        "PubChem CID": "pubchem_cid",
        "ChEMBL ID of Ligand": "chembl_id_ligand",
        "DrugBank ID of Ligand": "drugbank_id_ligand",
        "Date of publication": "date_of_publication",
        "Date in BindingDB": "date_in_bindingdb",
        "Institution": "institution",
    }

    present_feature_cols = [c for c in feature_map.keys() if c in cols]

    out_columns = ["target_uniprot_id", "molecular_smiles"] + [feature_map[c] for c in present_feature_cols]

    # Check if there's data to process - count total rows (minus header)
    print(f"Processing: {in_tsv}")
    total_rows = 0
    with open(in_tsv, "rb") as f:
        total_rows = sum(1 for _ in f) - 1  # minus header

    # print(f"Total rows: {total_rows}")

    # Only show progress bar when there's actual data to process
    should_show_progress = show_progress and total_rows > 0

    # Stream processing in chunks
    reader = pd.read_csv(
        in_tsv,
        sep="\t",
        dtype=str,
        chunksize=chunksize,
        low_memory=False,
    )

    # Prepare output file
    os.makedirs(os.path.dirname(out_tsv_path) or ".", exist_ok=True)

    pbar = tqdm(total=total_rows, desc="Processing BindingDB", unit="row", miniters=1) if should_show_progress else None

    # csv.writer for TSV output
    with open(out_tsv_path, 'w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f, delimiter='\t')
        # write header
        writer.writerow(out_columns)

        for chunk in reader:
            # Replace pandas NaN with None-like and keep '.' as missing marker at write time
            chunk = chunk.where(pd.notnull(chunk), None)

            rows_out: List[List[Optional[str]]] = []

            # iterate rows (dict for speed/clarity)
            for _, r in chunk.iterrows():
                row = r.to_dict()

                smi = _safe_get(row, smiles_col)
                if not smi:
                    continue

                organism = _safe_get(row, "Target Source Organism According to Curator or DataSource")
                if organism not in {"Homo sapiens", "Human", "Homo sapiens (Human)"}:
                    continue

                uniprots = _extract_uniprot_accessions_from_row(row, uniprot_cols)
                if not uniprots:
                    continue

                feat_vals = {}
                for raw_col in present_feature_cols:
                    feat_vals[feature_map[raw_col]] = _safe_get(row, raw_col)

                # Expand many-to-many: uniprot × smiles (smiles usually single string here)
                for u in uniprots:
                    row_data = [u, smi]
                    for col in [feature_map[c] for c in present_feature_cols]:
                        row_data.append(feat_vals[col] or '.')
                    rows_out.append(row_data)

            # batch write current chunk's results
            if rows_out:
                writer.writerows(rows_out)

            if pbar:
                pbar.update(len(chunk))

    if pbar:
        pbar.close()


# -------------------------
# Example entrypoint
# -------------------------

if __name__ == "__main__":
    # Default locations (adjust if needed)
    zip_path = "./data/BindingDB/BindingDB_All_202601_tsv.zip"

    # If you already have an extracted TSV (BindingDB_All.tsv), set it here:
    # tsv_path = "./data/BindingDB/BindingDB_All.tsv"
    # If tsv_path is None or file not found, the script will try:
    #   1) ./BindingDB_All.tsv
    #   2) extract from zip_path
    # tsv_path = None
    tsv_path = "./data/BindingDB/BindingDB_All.tsv"

    out_tsv = "./bindingdb_uniprot_smiles.tsv"

    print("Starting data extraction...")

    extract_uniprot_smiles_tsv(
        zip_path=zip_path,
        out_tsv_path=out_tsv,
        tsv_path=tsv_path,
        chunksize=2000,
        show_progress=True,
    )

    print(f"Completed. Saved TSV to: {out_tsv}")
