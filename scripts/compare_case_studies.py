"""Create descriptive comparisons and residue-level interface summaries."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


def summarize_residue_contributions(contacts: pd.DataFrame,
                                    chemical: pd.DataFrame | None = None) -> pd.DataFrame:
    """Summarize observed contacts per antibody residue; not an energetic hotspot score."""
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

    # Keep a stable output schema even when a complex has no candidates
    # of one or more interaction types.
    interaction_types = [
        "hydrogen_bond_candidate",
        "salt_bridge_candidate",
        "hydrophobic_contact",
    ]
    for column in ["hydrogen_bond_candidate_count", "salt_bridge_candidate_count", "hydrophobic_contact_count"]:
        result[column] = 0

    if chemical is not None and not chemical.empty:
        counts = chemical.groupby(
            ["antibody_chain", "antibody_residue", "interaction_type"]
        ).size().unstack(fill_value=0)
        counts = counts.reindex(columns=interaction_types, fill_value=0)
        counts.columns = [f"{c}_count" for c in counts.columns]
        result = result.merge(
            counts, on=["antibody_chain", "antibody_residue"], how="left"
        )
    else:
        for interaction_type in interaction_types:
            result[f"{interaction_type}_count"] = 0

    for interaction_type in interaction_types:
        column = f"{interaction_type}_count"
        if column not in result.columns:
            result[column] = 0
        result[column] = result[column].fillna(0).astype(int)

    return result.sort_values(
        ["unique_antigen_partners", "residue_pair_contacts",
         "atom_pairs_within_cutoff", "minimum_distance_A"],
        ascending=[False, False, False, True],
    ).reset_index(drop=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", default="results/automated")
    parser.add_argument("--pdb-ids", nargs="+", default=["1N8Z", "3WD5"])
    args = parser.parse_args()
    root = Path(args.results)

    summaries = {}
    for pdb_id in args.pdb_ids:
        path = root / pdb_id / f"{pdb_id}_summary.json"
        if not path.is_file():
            parser.error(f"Missing case-study summary: {path}")
        summaries[pdb_id] = json.loads(path.read_text())

    rows = []
    residue_frames = []
    cdr_frames = []
    chemical_frames = []
    for pdb_id, data in summaries.items():
        geo = data["geometric_summary"]
        chem_summary = data.get("chemical_interaction_summary", {})
        rows.append({
            "pdb_id": pdb_id,
            "antibody_chains": "+".join(data["antibody_chains"]),
            "antigen_chain": data["antigen_chain"],
            "residue_pair_contacts_5A": geo["residue_pair_count"],
            "antibody_residues": geo["antibody_residue_count"],
            "antigen_residues": geo["antigen_residue_count"],
            "atom_pairs_5A": geo["atom_pair_count"],
            "interface_BSA_A2": data["bsa_default"]["interface_bsa_A2"],
            "Hbond_candidates": chem_summary.get("hydrogen_bond_candidate", 0),
            "salt_bridge_candidates": chem_summary.get("salt_bridge_candidate", 0),
            "hydrophobic_contacts": chem_summary.get("hydrophobic_contact", 0),
        })

        case_dir = root / pdb_id
        contacts_path = case_dir / f"{pdb_id}_contacts_with_cdr.csv"
        if contacts_path.is_file():
            contacts = pd.read_csv(contacts_path)
            chemical_path = case_dir / f"{pdb_id}_chemical_interactions_with_cdr.csv"
            chemical = pd.read_csv(chemical_path) if chemical_path.is_file() else None
            residue_summary = summarize_residue_contributions(contacts, chemical)
            residue_summary.insert(0, "pdb_id", pdb_id)
            residue_frames.append(residue_summary)

        cdr_path = case_dir / f"{pdb_id}_cdr_summary.csv"
        if cdr_path.is_file():
            cdr = pd.read_csv(cdr_path)
            cdr.insert(0, "pdb_id", pdb_id)
            cdr_frames.append(cdr)

        chemical_by_cdr_path = case_dir / f"{pdb_id}_chemical_interactions_by_cdr.csv"
        if chemical_by_cdr_path.is_file():
            chem = pd.read_csv(chemical_by_cdr_path)
            chem.insert(0, "pdb_id", pdb_id)
            chemical_frames.append(chem)

    root.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(root / "antibody_interface_comparison.csv", index=False)
    if residue_frames:
        pd.concat(residue_frames, ignore_index=True).to_csv(
            root / "residue_contribution_comparison.csv", index=False
        )
    if cdr_frames:
        pd.concat(cdr_frames, ignore_index=True).to_csv(
            root / "cdr_contact_comparison.csv", index=False
        )
    if chemical_frames:
        pd.concat(chemical_frames, ignore_index=True).to_csv(
            root / "cdr_chemical_interaction_comparison.csv", index=False
        )

    report = {
        "case_studies": args.pdb_ids,
        "interpretation_note": (
            "Descriptive measurements from different antibody-antigen complexes; "
            "differences cannot be attributed solely to antibody quality. Antigen, "
            "epitope, construct, resolution, missing atoms and crystal context differ. "
            "Residue summaries rank observed geometric contact contributions only; "
            "they are not energetic hotspot predictions or affinity rankings."
        ),
        "comparison": rows,
    }
    (root / "antibody_interface_comparison.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
