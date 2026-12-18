"""Geometric antibody–antigen contact analysis."""
from __future__ import annotations

import numpy as np
import pandas as pd

from .structure import protein_residues, residue_label

COLUMNS = ["antibody_chain", "antibody_residue", "antigen_chain",
           "antigen_residue", "minimum_distance_A", "atom_pairs_within_cutoff"]


def _atom_coordinates(atoms):
    return np.asarray([atom.coord for atom in atoms], dtype=float)


def analyze_interface(model, antibody_chains: list[str], antigen_chain: str,
                      cutoff: float = 5.0) -> pd.DataFrame:
    """Return residue pairs with at least one heavy-atom pair within cutoff."""
    if not np.isfinite(cutoff) or cutoff <= 0:
        raise ValueError("cutoff must be a finite number greater than zero")
    if not antibody_chains:
        raise ValueError("At least one antibody chain must be selected")
    if len(set(antibody_chains)) != len(antibody_chains):
        raise ValueError("Antibody chain IDs must be unique")
    if antigen_chain in antibody_chains:
        raise ValueError("Antibody and antigen chains must be different")

    available = {chain.id for chain in model.get_chains()}
    missing = (set(antibody_chains) | {antigen_chain}) - available
    if missing:
        raise ValueError(f"Chain(s) not found in structure: {', '.join(sorted(missing))}")

    antigen_residues = list(protein_residues(model[antigen_chain]))
    rows = []
    for chain_id in antibody_chains:
        for ab_residue, ab_atoms in protein_residues(model[chain_id]):
            xyz_ab = _atom_coordinates(ab_atoms)
            for ag_residue, ag_atoms in antigen_residues:
                xyz_ag = _atom_coordinates(ag_atoms)
                distances = np.linalg.norm(xyz_ab[:, None, :] - xyz_ag[None, :, :], axis=2)
                within = distances <= cutoff
                if within.any():
                    rows.append({
                        "antibody_chain": chain_id,
                        "antibody_residue": residue_label(ab_residue),
                        "antigen_chain": antigen_chain,
                        "antigen_residue": residue_label(ag_residue),
                        "minimum_distance_A": round(float(distances.min()), 3),
                        "atom_pairs_within_cutoff": int(within.sum()),
                    })

    if not rows:
        return pd.DataFrame(columns=COLUMNS)
    return pd.DataFrame(rows, columns=COLUMNS).sort_values(
        ["minimum_distance_A", "antibody_chain", "antibody_residue", "antigen_residue"]
    ).reset_index(drop=True)


def summarize_interface(contacts: pd.DataFrame) -> dict:
    """Summarize geometric contacts; counts do not represent binding strength."""
    if contacts.empty:
        return {"residue_pair_count": 0, "antibody_residue_count": 0,
                "antigen_residue_count": 0, "atom_pair_count": 0,
                "contacts_by_antibody_chain": {}}
    by_chain = contacts.groupby("antibody_chain").size().to_dict()
    return {
        "residue_pair_count": int(len(contacts)),
        "antibody_residue_count": int(
            contacts[["antibody_chain", "antibody_residue"]].drop_duplicates().shape[0]),
        "antigen_residue_count": int(
            contacts[["antigen_chain", "antigen_residue"]].drop_duplicates().shape[0]),
        "atom_pair_count": int(contacts["atom_pairs_within_cutoff"].sum()),
        "contacts_by_antibody_chain": {str(k): int(v) for k, v in by_chain.items()},
    }
