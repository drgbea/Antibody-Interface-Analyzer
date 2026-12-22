"""Validation helpers for untrusted PDB inputs."""
from __future__ import annotations

import re

MAX_PDB_BYTES = 25 * 1024 * 1024
MAX_PDB_ATOMS = 250_000
MAX_PDB_RESIDUES = 25_000


def normalize_pdb_id(value: str) -> str:
    """Return an uppercase four-character PDB ID or raise ValueError."""
    pdb_id = value.strip().upper()
    if not re.fullmatch(r"[A-Z0-9]{4}", pdb_id):
        raise ValueError("PDB ID must contain exactly four letters or digits.")
    return pdb_id


def validate_pdb_size(data: bytes) -> None:
    """Reject PDB input larger than the configured byte limit."""
    if len(data) > MAX_PDB_BYTES:
        raise ValueError(f"PDB file exceeds the {MAX_PDB_BYTES // (1024 * 1024)} MB size limit.")


def validate_model_complexity(model) -> None:
    """Reject parsed coordinate models with excessive atoms or residues."""
    atom_count = sum(1 for _ in model.get_atoms())
    residue_count = sum(1 for _ in model.get_residues())
    if atom_count > MAX_PDB_ATOMS:
        raise ValueError(f"PDB model contains {atom_count:,} atoms; limit is {MAX_PDB_ATOMS:,}.")
    if residue_count > MAX_PDB_RESIDUES:
        raise ValueError(f"PDB model contains {residue_count:,} residues; limit is {MAX_PDB_RESIDUES:,}.")
