#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
@ File    : fetch_DrugBank.py
@ Time    : 2026/01/27 11:11:00
@ Author  : Wenyong Zhu
@ Version : 1.0.0
@ Desc    : Extract (UniProt accession, SMILES) pairs from DrugBank XML.
"""

import gzip
import re
from lxml import etree
import pandas as pd
from tqdm import tqdm

DB_NS = {"db": "http://www.drugbank.ca"}
DRUG_TAG = "{http://www.drugbank.ca}drug"


# Canonical UniProt accessions are usually:
# - 6 chars: [OPQ][0-9][A-Z0-9]{3}[0-9]
# - 10 chars: [A-NR-Z][0-9][A-Z0-9]{3}[0-9]([A-Z0-9]{3}[0-9])?
# We keep it permissive here, but we will additionally enforce "accession-only" rules.
_UNIPROT_LIKE_RE = re.compile(r"^[A-Z0-9]{6,10}$")


def _text(elem):
    return elem.text.strip() if (elem is not None and elem.text) else None


def _find_first_text(parent, xpath, namespaces=DB_NS):
    if parent is None:
        return None
    node = parent.find(xpath, namespaces=namespaces)
    return _text(node)


def _extract_smiles(drug):
    """
    Extract all SMILES strings for a drug.
    Prefer calculated-properties, then experimental-properties.
    Return a list of unique non-empty SMILES.
    """
    smiles = []

    for prop in drug.findall("db:calculated-properties/db:property", namespaces=DB_NS):
        kind = _find_first_text(prop, "db:kind")
        if kind and kind.strip().upper() == "SMILES":
            val = _find_first_text(prop, "db:value")
            if val:
                smiles.append(val)

    for prop in drug.findall("db:experimental-properties/db:property", namespaces=DB_NS):
        kind = _find_first_text(prop, "db:kind")
        if kind and kind.strip().upper() == "SMILES":
            val = _find_first_text(prop, "db:value")
            if val:
                smiles.append(val)

    seen = set()
    out = []
    for s in smiles:
        if s not in seen:
            seen.add(s)
            out.append(s)
    return out


def _extract_drug_features(drug):
    """
    Drug-level features. Missing values -> None.
    """
    drug_id = drug.findtext("db:drugbank-id[@primary='true']", namespaces=DB_NS)
    drug_name = drug.findtext("db:name", namespaces=DB_NS)
    drug_type = drug.get("type")

    groups = [
        g.text for g in drug.findall("db:groups/db:group", namespaces=DB_NS)
        if g is not None and g.text
    ]
    drug_status = ",".join(groups) if groups else None

    # calculated / experimental properties (first-seen wins)
    props = {}
    for section in ("calculated-properties", "experimental-properties"):
        for prop in drug.findall(f"db:{section}/db:property", namespaces=DB_NS):
            kind = _find_first_text(prop, "db:kind")
            val = _find_first_text(prop, "db:value")
            if kind and val and kind not in props:
                props[kind] = val

    # pathways (SMPDB)
    pathway_ids = []
    pathway_names = []
    for pw in drug.findall("db:pathways/db:pathway", namespaces=DB_NS):
        pid = pw.findtext("db:smpdb-id", namespaces=DB_NS)
        pname = pw.findtext("db:name", namespaces=DB_NS)
        if pid:
            pathway_ids.append(pid)
        if pname:
            pathway_names.append(pname)

    return {
        "drugbank_id": drug_id,
        "drug_name": drug_name,
        "drug_type": drug_type,
        "drug_status": drug_status,
        "drug_molecular_weight": props.get("Molecular Weight"),
        "drug_logP": props.get("logP"),
        "drug_rotatable_bond_count": props.get("Rotatable Bond Count"),
        "drug_refractivity": props.get("Refractivity"),
        "drug_polarizability": props.get("Polarizability"),
        "drug_pka_strongest_acidic": props.get("pKa (strongest acidic)"),
        "drug_pka_strongest_basic": props.get("pKa (strongest basic)"),
        "drug_inchikey": props.get("InChIKey"),
        "drug_pathway_ids": ";".join(pathway_ids) if pathway_ids else None,
        "drug_pathway_names": ";".join(pathway_names) if pathway_names else None,
    }


def _is_uniprot_resource(resource: str) -> bool:
    """
    Return True if resource string indicates a UniProt namespace.
    Accepts variants like:
    - UniProtKB
    - UniProt
    - UniProtKB/Swiss-Prot
    - UniProtKB/TrEMBL
    """
    if not resource:
        return False
    r = resource.strip()
    return r.startswith("UniProtKB") or r.startswith("UniProt")


def _normalize_uniprot_id(raw: str) -> str | None:
    """
    Normalize various UniProt identifier formats into a clean candidate token.

    Examples:
        - "UniProtKB:P06401" -> "P06401"
        - "P06401-2" -> "P06401" (drop isoform suffix)
        - "sp|P06401|PRGR_HUMAN" -> "P06401"
        - "tr|Q9XYZ1|ABC_HUMAN" -> "Q9XYZ1"
        - "https://www.uniprot.org/uniprot/P06401" -> "P06401"

    Returns:
        - normalized token (uppercase) or None
    """
    if not raw:
        return None
    s = raw.strip()
    if not s:
        return None

    # If it's a pipe-delimited UniProt format: sp|Pxxxxx|ENTRY
    if "|" in s:
        parts = [p.strip() for p in s.split("|") if p.strip()]
        # common: sp|P06401|PRGR_HUMAN -> pick the middle part if it looks like accession
        if len(parts) >= 2:
            s = parts[1]

    # Drop URL path fragments
    s = s.rstrip("/")

    # If it's like "UniProtKB:P06401" or "something:P06401"
    if ":" in s:
        s = s.split(":")[-1].strip()

    # If it's like "UniProtKB/Swiss-Prot" (shouldn't be an ID), keep as-is
    # If it's like "db:id" includes slash, take last token cautiously
    if "/" in s and len(s) > 12:
        # This might be a URL; take the last segment
        s = s.split("/")[-1].strip()

    # Drop isoform suffix: P06401-2 -> P06401
    if "-" in s:
        left, right = s.split("-", 1)
        # only drop if the suffix is numeric-ish
        if right.isdigit():
            s = left

    s = s.strip().upper()
    return s or None


def _is_uniprot_accession(token: str) -> bool:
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


def _maybe_add_uniprot_id(candidates: list, raw_val: str):
    """
    Normalize and add ONLY UniProt accessions.

    This intentionally filters out UniProt entry names like "PRGR_HUMAN".
    """
    norm = _normalize_uniprot_id(raw_val)
    if not norm:
        return
    # Accession-only output
    if _is_uniprot_accession(norm):
        candidates.append(norm)
    else:
        # Explicitly skip non-accession tokens (e.g., PRGR_HUMAN)
        return


def _extract_uniprots(entity_elem):
    """
    Extract UniProt accessions from either polypeptide OR non-polypeptide element.

    Priority:
        1) entity_elem attributes (id/source) if source indicates UniProt
        2) external-identifiers where resource indicates UniProt (expanded variants)
        3) fallback: external-identifiers whose resource contains UniProtKB / UniProt

    Returns a unique list preserving first-seen order.

    NOTE:
        Only UniProt accessions are kept. Entry names like PRGR_HUMAN are dropped.
    """
    if entity_elem is None:
        return []

    uniprots = []

    # --- (A) Try entity attributes first (covers cases where entity itself is UniProtKB) ---
    ent_id = entity_elem.get("id")          # e.g., "P12345" or "PRGR_HUMAN"
    ent_source = entity_elem.get("source")  # e.g., "UniProtKB/Swiss-Prot" or "UniProtKB"
    if ent_id and _is_uniprot_resource(ent_source):
        _maybe_add_uniprot_id(uniprots, ent_id)

    # Some XML variants might store the identifier as a child tag
    ent_id_child = entity_elem.findtext("db:id", namespaces=DB_NS)
    ent_source_child = entity_elem.findtext("db:source", namespaces=DB_NS)
    if ent_id_child and _is_uniprot_resource(ent_source_child):
        _maybe_add_uniprot_id(uniprots, ent_id_child)

    # --- (B) External identifiers ---
    for ext in entity_elem.findall("db:external-identifiers/db:external-identifier", namespaces=DB_NS):
        res = ext.findtext("db:resource", namespaces=DB_NS)
        val = ext.findtext("db:identifier", namespaces=DB_NS)

        if not val:
            continue

        # Accept UniProtKB/Swiss-Prot, UniProtKB/TrEMBL, UniProtKB, UniProt, etc.
        if _is_uniprot_resource(res):
            _maybe_add_uniprot_id(uniprots, val)
        # Extra fallback for odd resource strings that still contain UniProtKB / UniProt
        elif res and ("UniProtKB" in res or "UniProt" in res):
            _maybe_add_uniprot_id(uniprots, val)

    # Unique preserve order
    seen = set()
    out = []
    for u in uniprots:
        if u not in seen:
            seen.add(u)
            out.append(u)
    return out


def _extract_protein_side_features(relation_elem, entity_elem):
    """
    Protein-side features shared across target/enzyme/transporter/carrier.

    Supports:
    - polypeptide (rich annotations)
    - non-polypeptide (usually sparse)

    Columns:
    - target_uniprot_name: from entity name if available
    - target_gene_name: polypeptide/gene-name (None for non-polypeptide)
    - target_cellular_location: polypeptide/cellular-location (None for non-polypeptide)
    - target_organism: relation_elem/organism
    - target_known_action: relation_elem/known-action
    - target_actions: relation_elem/actions/action
    """
    organism = relation_elem.findtext("db:organism", namespaces=DB_NS)
    known_action = relation_elem.findtext("db:known-action", namespaces=DB_NS)

    gene = None
    cellular_location = None
    entity_name = None

    if entity_elem is not None:
        entity_name = entity_elem.findtext("db:name", namespaces=DB_NS)
        gene = entity_elem.findtext("db:gene-name", namespaces=DB_NS)
        cellular_location = entity_elem.findtext("db:cellular-location", namespaces=DB_NS)

    actions = [
        a.text for a in relation_elem.findall("db:actions/db:action", namespaces=DB_NS)
        if a is not None and a.text
    ]
    actions_str = ",".join(actions) if actions else None

    return {
        "target_uniprot_name": entity_name,
        "target_gene_name": gene,
        "target_organism": organism,
        "target_known_action": known_action,
        "target_actions": actions_str,
        "target_cellular_location": cellular_location,
    }


def _iter_relations(drug):
    """
    Iterate all drug-protein relation elements across categories.

    Yields tuples: (relation_type, relation_elem)
    relation_type in {"target","enzyme","transporter","carrier"}
    """
    mapping = [
        ("target", "db:targets/db:target"),
        ("enzyme", "db:enzymes/db:enzyme"),
        ("transporter", "db:transporters/db:transporter"),
        ("carrier", "db:carriers/db:carrier"),
    ]
    for rel_type, xpath in mapping:
        for rel in drug.findall(xpath, namespaces=DB_NS):
            yield rel_type, rel


def _iter_relation_entities(rel):
    """
    Yield available relation entity nodes for a given relation element.

    DrugBank relations may contain:
        - db:polypeptide
        - db:non-polypeptide

    This function yields (entity_kind, entity_elem).
    """
    for pol in rel.findall("db:polypeptide", namespaces=DB_NS):
        yield "polypeptide", pol
    for npp in rel.findall("db:non-polypeptide", namespaces=DB_NS):
        yield "non-polypeptide", npp


def extract_uniprot_smiles_tsv(
    xml_gz_path: str,
    out_tsv_path: str,
    only_known_action_yes: bool = False,
    show_progress: bool = True,
):
    """
    Extract rows where each row is one (target_uniprot_id, molecular_smiles) pair
    expanded across relation types: targets/enzymes/transporters/carriers.

    IMPORTANT:
        - The first column outputs ONLY UniProt accessions (e.g., P06401).
        - UniProt entry names (e.g., PRGR_HUMAN) are filtered out.
    """
    rows = []

    # Count total drugs for progress bar (optional)
    total = None
    if show_progress:
        total = 0
        with gzip.open(xml_gz_path, "rb") as f:
            for _, elem in etree.iterparse(f, events=("end",), tag=DRUG_TAG):
                total += 1
                elem.clear()
                while elem.getprevious() is not None:
                    del elem.getparent()[0]

    context = etree.iterparse(
        gzip.open(xml_gz_path, "rb"),
        events=("end",),
        tag=DRUG_TAG,
        huge_tree=True,
    )

    pbar = tqdm(total=total, desc="Parsing DrugBank drugs", unit="drug") if show_progress else None

    for _, drug in context:
        drug_feats = _extract_drug_features(drug)
        smiles_list = _extract_smiles(drug)

        # Skip drugs without SMILES (no pairing possible)
        if not smiles_list:
            drug.clear()
            while drug.getprevious() is not None:
                del drug.getparent()[0]
            if pbar:
                pbar.update(1)
            continue

        for rel_type, rel in _iter_relations(drug):
            if only_known_action_yes:
                if rel.findtext("db:known-action", namespaces=DB_NS) != "yes":
                    continue

            organism = rel.findtext("db:organism", namespaces=DB_NS)
            if organism != "Humans":
                continue

            for entity_kind, entity in _iter_relation_entities(rel):
                uniprots = _extract_uniprots(entity)

                # If no accession found, skip (drops entry-name-only cases)
                if not uniprots:
                    continue

                protein_feats = _extract_protein_side_features(rel, entity)

                # Keep entity kind for debugging/QA (optional)
                protein_feats = {
                    **protein_feats,
                    "drug_protein_entity_kind": entity_kind,
                }

                # Expand many-to-many: uniprot × smiles
                for u in uniprots:
                    for smi in smiles_list:
                        rows.append({
                            "target_uniprot_id": u,
                            "molecular_smiles": smi,
                            "drug_protein_relation_type": rel_type,
                            **protein_feats,
                            **drug_feats,
                        })

        drug.clear()
        while drug.getprevious() is not None:
            del drug.getparent()[0]

        if pbar:
            pbar.update(1)

    if pbar:
        pbar.close()

    df = pd.DataFrame(rows)

    # Force column ordering: first two columns fixed
    front_cols = ["target_uniprot_id", "molecular_smiles"]
    other_cols = [c for c in df.columns if c not in front_cols]
    df = df[front_cols + other_cols]

    df.to_csv(out_tsv_path, sep="\t", index=False, na_rep=".")
    return df


if __name__ == "__main__":
    xml_gz = "./data/DrugBank/drugbank_all_full_database.xml.gz"
    out_tsv = "./drugbank_uniprot_smiles.tsv"

    print("Starting data extraction...")

    df = extract_uniprot_smiles_tsv(
        xml_gz_path=xml_gz,
        out_tsv_path=out_tsv,
        only_known_action_yes=False,
        show_progress=True,
    )

    # print(df.head())
    # print(df.shape)

    print(f"Completed. Saved TSV to: {out_tsv}")
