"""Create a side-by-side comparison of the two antibody interface case studies."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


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
    for pdb_id, data in summaries.items():
        geo = data["geometric_summary"]
        chem = data.get("chemical_interaction_summary", {})
        rows.append({
            "pdb_id": pdb_id,
            "antibody_chains": "+".join(data["antibody_chains"]),
            "antigen_chain": data["antigen_chain"],
            "residue_pair_contacts_5A": geo["residue_pair_count"],
            "antibody_residues": geo["antibody_residue_count"],
            "antigen_residues": geo["antigen_residue_count"],
            "atom_pairs_5A": geo["atom_pair_count"],
            "interface_BSA_A2": data["bsa_default"]["interface_bsa_A2"],
            "Hbond_candidates": chem.get("hydrogen_bond_candidate", 0),
            "salt_bridge_candidates": chem.get("salt_bridge_candidate", 0),
            "hydrophobic_contacts": chem.get("hydrophobic_contact", 0),
        })

    comparison = pd.DataFrame(rows)
    root.mkdir(parents=True, exist_ok=True)
    comparison.to_csv(root / "antibody_interface_comparison.csv", index=False)

    cdr_frames = []
    chemical_frames = []
    for pdb_id in args.pdb_ids:
        case_dir = root / pdb_id
        cdr_path = case_dir / f"{pdb_id}_cdr_summary.csv"
        if cdr_path.is_file():
            cdr = pd.read_csv(cdr_path)
            cdr.insert(0, "pdb_id", pdb_id)
            cdr_frames.append(cdr)
        chemical_path = case_dir / f"{pdb_id}_chemical_interactions_by_cdr.csv"
        if chemical_path.is_file():
            chem = pd.read_csv(chemical_path)
            chem.insert(0, "pdb_id", pdb_id)
            chemical_frames.append(chem)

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
            "These are descriptive measurements from different antibody-antigen "
            "complexes. Differences cannot be attributed solely to antibody quality: "
            "antigen identity, epitope, structure resolution, construct, missing atoms, "
            "and crystallographic context differ. No affinity ranking is implied."
        ),
        "comparison": rows,
    }
    (root / "antibody_interface_comparison.json").write_text(
        json.dumps(report, indent=2)
    )
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
