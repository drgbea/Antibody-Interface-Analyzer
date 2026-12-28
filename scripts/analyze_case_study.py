"""Run reproducible contact, CDR, and BSA analyses for an antibody complex."""
import argparse
import json
import math
from pathlib import Path
import urllib.request
import warnings

import pandas as pd
from Bio.PDB import PDBParser

from src.contacts import analyze_interface, summarize_interface
from src.bsa import calculate_buried_surface_area
from src.interactions import (
    analyze_chemical_interactions, summarize_chemical_interactions,
    annotate_interactions_with_cdr, summarize_chemical_interactions_by_region,
)
from src.input_validation import (
    MAX_PDB_SIZE_BYTES, validate_chain_ids, validate_model_complexity,
    validate_pdb_id, validate_pdb_size,
)
from src.numbering import (
    number_antibody_chain,
    annotate_contacts_with_cdr,
    summarize_cdr_contribution,
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdb-id", default="1N8Z", help="RCSB PDB identifier.")
    parser.add_argument("--pdb", default=None, help="Optional local PDB file.")
    parser.add_argument("--antibody-chains", nargs=2, default=["A", "B"],
                        metavar=("LIGHT", "HEAVY"))
    parser.add_argument("--antigen-chain", default="C")
    parser.add_argument("--out", default="results/automated")
    parser.add_argument("--bsa-points", type=int, nargs="+", default=[100, 300, 500])
    parser.add_argument("--cutoffs", type=float, nargs="+", default=[4.0, 5.0, 6.0])
    args = parser.parse_args()

    try:
        pdb_id = validate_pdb_id(args.pdb_id)
        antibody_chains = args.antibody_chains
        antigen_chain = args.antigen_chain
        validate_chain_ids(antibody_chains, antigen_chain)
    except ValueError as exc:
        parser.error(str(exc))
    if any(n < 20 for n in args.bsa_points):
        parser.error("Every --bsa-points value must be at least 20")
    if any(not math.isfinite(c) or c <= 0 for c in args.cutoffs):
        parser.error("Every --cutoffs value must be finite and greater than zero")
    if 5.0 not in args.cutoffs:
        parser.error("--cutoffs must include 5.0 Å as the reference threshold")
    if len(set(args.bsa_points)) != len(args.bsa_points) or len(set(args.cutoffs)) != len(args.cutoffs):
        parser.error("Values in --bsa-points and --cutoffs must be unique")

    if args.pdb:
        pdb_path = Path(args.pdb)
        if not pdb_path.is_file():
            parser.error(f"Local PDB file does not exist or is not a regular file: {pdb_path}")
    else:
        pdb_path = Path(f"{pdb_id}.pdb")
        if pdb_path.is_symlink():
            parser.error(f"Refusing to use a symbolic link as the downloaded PDB target: {pdb_path}")
        if pdb_path.exists() and not pdb_path.is_file():
            parser.error(f"PDB target exists but is not a regular file: {pdb_path}")
    if not args.pdb and not pdb_path.exists():
        url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
        request = urllib.request.Request(url, headers={"User-Agent": "AntibodyInterfaceAnalyzer/0.4"})
        try:
            with urllib.request.urlopen(request, timeout=30) as response:
                content_length = response.headers.get("Content-Length")
                if content_length and int(content_length) > MAX_PDB_SIZE_BYTES:
                    parser.error("The downloaded PDB exceeds the 25 MB size limit.")
                pdb_bytes = response.read(MAX_PDB_SIZE_BYTES + 1)
            validate_pdb_size(len(pdb_bytes))
            pdb_path.write_bytes(pdb_bytes)
        except ValueError as exc:
            parser.error(str(exc))

    try:
        validate_pdb_size(pdb_path.stat().st_size)
    except (OSError, ValueError) as exc:
        parser.error(f"Invalid PDB input: {exc}")

    structure = PDBParser(QUIET=True).get_structure(pdb_id, str(pdb_path))
    models = list(structure.get_models())
    if not models:
        parser.error(f"The PDB file does not contain a coordinate model: {pdb_path}")
    model = models[0]
    try:
        validate_model_complexity(model)
    except ValueError as exc:
        parser.error(str(exc))
    if len(models) > 1:
        warnings.warn(
            f"{pdb_path} contains {len(models)} coordinate models. "
            "This analysis uses only the first model and does not calculate ensemble averages.",
            UserWarning,
        )
    available = {chain.id for chain in model.get_chains()}
    missing = set(antibody_chains + [antigen_chain]) - available
    if missing:
        parser.error(f"Chain(s) not found in {pdb_id}: {', '.join(sorted(missing))}")

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    prefix = pdb_id

    contacts = analyze_interface(model, antibody_chains, antigen_chain, 5.0)
    mappings = [
        number_antibody_chain(model[chain_id], chain_id, scheme="imgt", cdr_definition="imgt")
        for chain_id in antibody_chains
    ]
    mapping = pd.concat(mappings, ignore_index=True)
    annotated = annotate_contacts_with_cdr(contacts, mapping)
    cdr_summary = summarize_cdr_contribution(annotated)
    chemical_interactions = analyze_chemical_interactions(
        model, antibody_chains, antigen_chain
    )
    chemical_summary = summarize_chemical_interactions(chemical_interactions)
    chemical_annotated = annotate_interactions_with_cdr(chemical_interactions, mapping)
    chemical_cdr_summary = summarize_chemical_interactions_by_region(chemical_annotated)

    contacts.to_csv(out / f"{prefix}_contacts_5A.csv", index=False)
    mapping.to_csv(out / f"{prefix}_imgt_mapping.csv", index=False)
    annotated.to_csv(out / f"{prefix}_contacts_with_cdr.csv", index=False)
    cdr_summary.to_csv(out / f"{prefix}_cdr_summary.csv", index=False)
    chemical_interactions.to_csv(
        out / f"{prefix}_chemical_interactions.csv", index=False
    )
    chemical_annotated.to_csv(
        out / f"{prefix}_chemical_interactions_with_cdr.csv", index=False
    )
    chemical_cdr_summary.to_csv(
        out / f"{prefix}_chemical_interactions_by_cdr.csv", index=False
    )

    cutoff_rows = []
    for cutoff in sorted(args.cutoffs):
        cutoff_contacts = analyze_interface(model, antibody_chains, antigen_chain, cutoff)
        metrics = summarize_interface(cutoff_contacts)
        cutoff_rows.append({"cutoff_A": cutoff, **metrics})
        if abs(cutoff - 5.0) > 1e-9:
            label = str(cutoff).replace(".", "p")
            cutoff_contacts.to_csv(out / f"{prefix}_contacts_{label}A.csv", index=False)
    pd.DataFrame(cutoff_rows).to_csv(out / f"{prefix}_cutoff_sensitivity.csv", index=False)

    bsa_by_points = {}
    for points in sorted(args.bsa_points):
        bsa_by_points[str(points)] = calculate_buried_surface_area(
            model, antibody_chains, antigen_chain, n_points=points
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
        bsa_rows.append({"n_points": int(points), **values,
                         "change_vs_previous_percent": relative_change})
        previous_bsa = current_bsa
    pd.DataFrame(bsa_rows).to_csv(out / f"{prefix}_bsa_convergence.csv", index=False)

    summary = {
        "pdb_id": pdb_id,
        "coordinate_model_count": len(models),
        "analyzed_model_index_zero_based": 0,
        "ensemble_averaged": False,
        "antibody_chains": antibody_chains,
        "antigen_chain": antigen_chain,
        "reference_cutoff_A": 5.0,
        "geometric_summary": summarize_interface(contacts),
        "cutoff_sensitivity": cutoff_rows,
        "bsa_default": bsa_by_points.get("100"),
        "bsa_convergence": bsa_by_points,
        "bsa_relative_change_vs_previous_percent": bsa_relative_changes,
        "chemical_interaction_summary": chemical_summary,
        "chemical_interactions_by_cdr": chemical_cdr_summary.to_dict(orient="records"),
        "chemical_interaction_cutoffs_A": {
            "hydrogen_bond_candidate": 3.5,
            "salt_bridge_candidate": 4.0,
            "hydrophobic_contact": 4.5,
        },
        "hydrogen_bond_caveat": (
            "Distance-only donor-acceptor candidates; hydrogen positions and "
            "D-H-A angles are not validated when explicit hydrogens are absent."
        ),
        "cdr_definition": "IMGT",
        "numbering_scheme": "IMGT",
        "cdr_summary": cdr_summary.to_dict(orient="records"),
        "numbered_chain_types": {
            str(frame["antibody_chain"].iloc[0]): str(frame["chain_type"].iloc[0])
            for frame in mappings
        },
    }
    (out / f"{prefix}_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
