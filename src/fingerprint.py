"""RDKit fingerprint setup and molecule-to-fingerprint conversion."""
from __future__ import annotations

from typing import Optional

try:
    from rdkit import Chem
    from rdkit import rdBase
    from rdkit.Chem import DataStructs
    from rdkit.Chem import rdFingerprintGenerator

    rdBase.DisableLog("rdApp.*")
    MORGAN_FINGERPRINT_GENERATOR = rdFingerprintGenerator.GetMorganGenerator(
        radius=2,
        fpSize=2048,
    )
    RDKIT_IMPORT_ERROR: Optional[Exception] = None
except Exception as exc:  # pragma: no cover
    Chem = None  # type: ignore[assignment]
    DataStructs = None  # type: ignore[assignment]
    MORGAN_FINGERPRINT_GENERATOR = None  # type: ignore[assignment]
    RDKIT_IMPORT_ERROR = exc


def ensure_rdkit_available() -> None:
    if RDKIT_IMPORT_ERROR is not None:
        raise ImportError(
            "RDKit is required for similarity search. Install dependencies via requirements.txt "
            f"(original error: {RDKIT_IMPORT_ERROR})"
        )


def molecule_to_fingerprint(smiles: str):
    """Convert a SMILES string to a Morgan fingerprint, or None if invalid."""
    ensure_rdkit_available()
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    return MORGAN_FINGERPRINT_GENERATOR.GetFingerprint(mol)
