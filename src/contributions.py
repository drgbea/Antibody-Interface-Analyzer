"""Residue-level geometric interface contribution summaries."""
from __future__ import annotations

import pandas as pd


def summarize_residue_contributions(contacts: pd.DataFrame, chemical: pd.DataFrame | None = None) -> pd.DataFrame:
    """Summarize observed contacts per antibody residue, not energetic hotspots."""
    required = {"antibody_chain", "antibody_residue", "antigen_residue", "minimum_distance_A", "atom_pairs_within_cutoff", "imgt_position", "region"}
    missing = required.difference(contacts.columns)
    if missing:
        raise ValueError(f"Contacts table is missing columns: {sorted(missing)}")
    result = contacts.groupby(["antibody_chain", "antibody_residue", "imgt_position", "region"], dropna=False).agg(
        unique_antigen_partners=("antigen_residue", "nunique"),
        residue_pair_contacts=("antigen_residue", "size"),
        atom_pairs_within_cutoff=("atom_pairs_within_cutoff", "sum"),
        minimum_distance_A=("minimum_distance_A", "min"),
    ).reset_index()
    expected = ["hydrogen_bond_candidate_count", "salt_bridge_candidate_count", "hydrophobic_contact_count"]
    for column in expected:
        result[column] = 0
    if chemical is not None and not chemical.empty:
        counts = chemical.groupby(["antibody_chain", "antibody_residue", "interaction_type"]).size().unstack(fill_value=0)
        counts.columns = [f"{name}_count" for name in counts.columns]
        result = result.merge(counts, on=["antibody_chain", "antibody_residue"], how="left")
        for column in counts.columns:
            if column not in result.columns:
                result[column] = 0
            result[column] = result[column].fillna(0).astype(int)
    return result.sort_values(
        ["unique_antigen_partners", "residue_pair_contacts", "atom_pairs_within_cutoff", "minimum_distance_A"],
        ascending=[False, False, False, True],
    ).reset_index(drop=True)
