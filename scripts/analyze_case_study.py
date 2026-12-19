"""Run reproducible contact, CDR, and BSA sensitivity analyses for PDB 1N8Z."""
import argparse
import json
import math
from pathlib import Path
import urllib.request

import pandas as pd
from Bio.PDB import PDBParser

from src.contacts import analyze_interface, summarize_interface
from src.bsa import calculate_buried_surface_area
from src.numbering import (
    number_antibody_chain,
    annotate_contacts_with_cdr,
    summarize_cdr_contribution,
)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--pdb", default="1N8Z.pdb")
    parser.add_argument("--out", default="results")
    parser.add_argument(
        "--bsa-points", type=int, nargs="+", default=[100, 300, 500],
        help="Shrake-Rupley surface points per atom for BSA convergence analysis.",
    )
    parser.add_argument(
        "--cutoffs", type=float, nargs="+", default=[4.0, 5.0, 6.0],
        help="Heavy-atom distance cutoffs (Å) for contact sensitivity analysis.",
    )
    args = parser.parse_args()

    if any(n < 20 for n in args.bsa_points):
        parser.error("Every --bsa-points value must be at least 20")
    if any(not math.isfinite(c) or c <= 0 for c in args.cutoffs):
        parser.error("Every --cutoffs value must be finite and greater than zero")
    if 5.0 not in args.cutoffs:
        parser.error("--cutoffs must include 5.0 Å as the reference threshold")
    if len(set(args.bsa_points)) != len(args.bsa_points):
        parser.error("--bsa-points values must be unique")
    if len(set(args.cutoffs)) != len(args.cutoffs):
        parser.error("--cutoffs values must be unique")

    pdb_path = Path(args.pdb)
    if not pdb_path.exists():
        url = "https://files.rcsb.org/download/1N8Z.pdb"
        request = urllib.request.Request(
            url, headers={"User-Agent": "AntibodyInterfaceAnalyzer/0.3"}
        )
        with urllib.request.urlopen(request, timeout=30) as response:
            pdb_path.write_bytes(response.read())

    structure = PDBParser(QUIET=True).get_structure("1N8Z", str(pdb_path))
    model = next(structure.get_models())
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    # Reference contact table and CDR annotation at the conventional 5 Å cutoff.
    contacts = analyze_interface(model, ["A", "B"], "C", 5.0)
    light_map = number_antibody_chain(
        model["A"], "A", scheme="imgt", cdr_definition="imgt"
    )
    heavy_map = number_antibody_chain(
        model["B"], "B", scheme="imgt", cdr_definition="imgt"
    )
    mapping = pd.concat([light_map, heavy_map], ignore_index=True)
    annotated = annotate_contacts_with_cdr(contacts, mapping)
    cdr_summary = summarize_cdr_contribution(annotated)

    contacts.to_csv(out / "1N8Z_contacts_5A.csv", index=False)
    mapping.to_csv(out / "1N8Z_imgt_mapping.csv", index=False)
    annotated.to_csv(out / "1N8Z_contacts_with_cdr.csv", index=False)
    cdr_summary.to_csv(out / "1N8Z_cdr_summary.csv", index=False)

    # Sensitivity to the selected heavy-atom distance cutoff.
    cutoff_rows = []
    for cutoff in sorted(args.cutoffs):
        cutoff_contacts = analyze_interface(model, ["A", "B"], "C", cutoff)
        metrics = summarize_interface(cutoff_contacts)
        cutoff_rows.append({"cutoff_A": cutoff, **metrics})
        if abs(cutoff - 5.0) > 1e-9:
            label = str(cutoff).replace(".", "p")
            cutoff_contacts.to_csv(
                out / f"1N8Z_contacts_{label}A.csv", index=False
            )
    cutoff_df = pd.DataFrame(cutoff_rows)
    cutoff_df.to_csv(out / "1N8Z_cutoff_sensitivity.csv", index=False)

    # BSA convergence with increasing Shrake-Rupley surface sampling.
    bsa_by_points = {}
    for points in sorted(args.bsa_points):
        bsa_by_points[str(points)] = calculate_buried_surface_area(
            model, ["A", "B"], "C", n_points=points
        )
    bsa_rows = []
    bsa_relative_changes = {}
    previous_bsa = None
    for points, values in bsa_by_points.items():
        current_bsa = values["interface_bsa_A2"]
        relative_change = None
        if previous_bsa is not None and previous_bsa != 0:
            relative_change = abs(current_bsa - previous_bsa) / abs(previous_bsa) * 100
        bsa_relative_changes[points] = relative_change
        bsa_rows.append({
            "n_points": int(points),
            **values,
            "change_vs_previous_percent": relative_change,
        })
        previous_bsa = current_bsa
    bsa_df = pd.DataFrame(bsa_rows)
    bsa_df.to_csv(out / "1N8Z_bsa_convergence.csv", index=False)

    summary = {
        "pdb_id": "1N8Z",
        "reference_cutoff_A": 5.0,
        "geometric_summary": summarize_interface(contacts),
        "cutoff_sensitivity": cutoff_rows,
        "bsa_default": bsa_by_points[str(100)] if "100" in bsa_by_points else None,
        "bsa_convergence": bsa_by_points,
        "bsa_relative_change_vs_previous_percent": bsa_relative_changes,
        "cdr_definition": "IMGT",
        "numbering_scheme": "IMGT",
        "cdr_summary": cdr_summary.to_dict(orient="records"),
        "numbered_light_chain_type": str(light_map["chain_type"].iloc[0]),
        "numbered_heavy_chain_type": str(heavy_map["chain_type"].iloc[0]),
    }
    (out / "1N8Z_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
