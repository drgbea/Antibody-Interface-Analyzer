"""Validation helpers for untrusted PDB inputs and output labels."""
from __future__ import annotations

import re
from pathlib import Path

MAX_PDB_SIZE_BYTES = 25 * 1024 * 1024
MAX_PDB_ATOMS = 250_000
MAX_PDB_RESIDUES = 25_000
_PDB_ID_RE = re.compile(r"^[0-9][A-Za-z0-9]{3}$")
_CHAIN_ID_RE = re.compile(r"^[A-Za-z0-9]$")
_SAFE_STEM_RE = re.compile(r"[^A-Za-z0-9_-]+")


def validate_pdb_id(value: str) -> str:
    """Return a normalized four-character RCSB PDB ID or raise ValueError."""
    normalized = value.strip().upper()
    if not _PDB_ID_RE.fullmatch(normalized):
        raise ValueError("PDB ID must contain exactly four characters: a digit followed by three letters or digits.")
    return normalized


def validate_chain_ids(antibody_chains: list[str], antigen_chain: str) -> None:
    """Validate PDB-format single-character chain identifiers and uniqueness."""
    selected = list(antibody_chains) + [antigen_chain]
    if any(not isinstance(chain, str) or not _CHAIN_ID_RE.fullmatch(chain) for chain in selected):
        raise ValueError("Chain IDs must each be a single ASCII letter or digit.")
    if len(set(selected)) != len(selected):
        raise ValueError("The two antibody chains and antigen chain must be distinct.")


def validate_pdb_size(size: int) -> None:
    """Reject empty PDB files and files larger than the configured safety limit."""
    if size <= 0:
        raise ValueError("The PDB file is empty.")
    if size > MAX_PDB_SIZE_BYTES:
        limit_mb = MAX_PDB_SIZE_BYTES // (1024 * 1024)
        raise ValueError(f"PDB file exceeds the {limit_mb} MB size limit.")


def safe_filename_stem(filename: str) -> str:
    """Create a short, filesystem-safe stem from an untrusted uploaded filename."""
    basename = Path(filename).name
    stem = Path(basename).stem
    if basename.startswith(".") and basename.count(".") == 1:
        stem = ""
    safe = _SAFE_STEM_RE.sub("_", stem).strip("._-")
    return safe[:80] or "uploaded_structure"


def validate_model_complexity(model) -> None:
    """Reject parsed coordinate models exceeding atom or residue limits."""
    atom_count = sum(1 for _ in model.get_atoms())
    residue_count = sum(1 for _ in model.get_residues())
    if atom_count > MAX_PDB_ATOMS:
        raise ValueError(
            f"PDB model contains {atom_count:,} atoms; limit is {MAX_PDB_ATOMS:,}."
        )
    if residue_count > MAX_PDB_RESIDUES:
        raise ValueError(
            f"PDB model contains {residue_count:,} residues; limit is {MAX_PDB_RESIDUES:,}."
        )
