"""Residue-level geometric interface contribution summaries."""
from __future__ import annotations

import pandas as pd


INTERACTION_TYPES = (
    "hydrogen_bond_candidate",
    "salt_bridge_candidate",
    "hydrophobic_contact",
)


def summarize_residue_contributions(
    contacts: pd.DataFrame,
    chemical: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Summarize observed contacts per antibody residue, not energetic hotspots."""
    required = {
        "antibody_chain", "antibody_residue", "antigen_residue",
        "minimum_distance_A", "atom_pairs_within_cutoff", "imgt_position", "region",
    }
    missing = required.difference(contacts.columns)
    if missing:
        raise ValueError(f"Contacts table is missing columns: {sorted(missing)}")

    result = contacts.groupby(
        ["antibody_chain", "antibody_residue", "imgt_position", "region"],
        dropna=False,
    ).agg(
        unique_antigen_partners=("antigen_residue", "nunique"),
        residue_pair_contacts=("antigen_residue", "size"),
        atom_pairs_within_cutoff=("atom_pairs_within_cutoff", "sum"),
        minimum_distance_A=("minimum_distance_A", "min"),
    ).reset_index()

    for kind in INTERACTION_TYPES:
        result[f"{kind}_count"] = 0

    if chemical is not None and not chemical.empty:
        chemical_required = {"antibody_chain", "antibody_residue", "interaction_type"}
        missing_chemical = chemical_required.difference(chemical.columns)
        if missing_chemical:
            raise ValueError(
                f"Chemical interactions table is missing columns: {sorted(missing_chemical)}"
            )
        counts = chemical.groupby(
            ["antibody_chain", "antibody_residue", "interaction_type"]
        ).size().unstack(fill_value=0).reindex(columns=INTERACTION_TYPES, fill_value=0)
        counts.columns = [f"{kind}_count" for kind in counts.columns]
        result = result.drop(
            columns=[f"{kind}_count" for kind in INTERACTION_TYPES]
        ).merge(
            counts.reset_index(),
            on=["antibody_chain", "antibody_residue"],
            how="left",
            validate="many_to_one",
        )

    for kind in INTERACTION_TYPES:
        column = f"{kind}_count"
        result[column] = result[column].fillna(0).astype(int)

    return result.sort_values(
        ["unique_antigen_partners", "residue_pair_contacts",
         "atom_pairs_within_cutoff", "minimum_distance_A"],
        ascending=[False, False, False, True],
    ).reset_index(drop=True)
