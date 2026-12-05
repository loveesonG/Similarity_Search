"""RDKit fingerprint and Tanimoto similarity tests."""
from __future__ import annotations

import pytest
from rdkit.Chem import DataStructs

from src.tests import molecule_to_fingerprint, MORGAN_FINGERPRINT_GENERATOR


# ---------------------------------------------------------------------------
# molecule_to_fingerprint
# ---------------------------------------------------------------------------

def test_valid_smiles_returns_bitvect():
    fp = molecule_to_fingerprint("CC")
    assert fp is not None


def test_invalid_smiles_returns_none():
    fp = molecule_to_fingerprint("INVALID_SMILES_XYZ")
    assert fp is None


def test_clearly_invalid_smiles_returns_none():
    # RDKit parses "" as a valid empty molecule; use a structurally impossible string instead
    fp = molecule_to_fingerprint("C(((((")
    assert fp is None


def test_fingerprint_is_2048_bits():
    fp = molecule_to_fingerprint("c1ccccc1")
    assert fp is not None
    assert fp.GetNumBits() == 2048


# ---------------------------------------------------------------------------
# Tanimoto similarity
# ---------------------------------------------------------------------------

def test_identical_smiles_tanimoto_one():
    fp1 = molecule_to_fingerprint("CC")
    fp2 = molecule_to_fingerprint("CC")
    assert fp1 is not None and fp2 is not None
    score = DataStructs.TanimotoSimilarity(fp1, fp2)
    assert score == pytest.approx(1.0)


def test_benzene_toluene_tanimoto_above_threshold():
    """Benzene and toluene share the aromatic ring; ECFP4 Tanimoto is ~0.27."""
    fp_benzene = molecule_to_fingerprint("c1ccccc1")
    fp_toluene = molecule_to_fingerprint("Cc1ccccc1")
    assert fp_benzene is not None and fp_toluene is not None
    score = DataStructs.TanimotoSimilarity(fp_benzene, fp_toluene)
    assert score > 0.2


def test_unrelated_molecules_tanimoto_below_threshold():
    """Ethane and caffeine should be dissimilar (Tanimoto < 0.3)."""
    fp_ethane = molecule_to_fingerprint("CC")
    fp_caffeine = molecule_to_fingerprint("CN1C=NC2=C1C(=O)N(C(=O)N2C)C")
    assert fp_ethane is not None and fp_caffeine is not None
    score = DataStructs.TanimotoSimilarity(fp_ethane, fp_caffeine)
    assert score < 0.3


def test_bulk_tanimoto_length_matches_query_count():
    """BulkTanimotoSimilarity returns one score per query fingerprint."""
    smiles_list = ["CC", "c1ccccc1", "CCO", "CCCC"]
    fps = [molecule_to_fingerprint(s) for s in smiles_list]
    assert all(fp is not None for fp in fps)
    probe = molecule_to_fingerprint("Cc1ccccc1")
    scores = DataStructs.BulkTanimotoSimilarity(probe, fps)
    assert len(scores) == len(smiles_list)
