"""Run the 1N8Z case study and write contact/CDR tables."""
import argparse
import json
from pathlib import Path
import urllib.request

import pandas as pd
from Bio.PDB import PDBParser

from src.contacts import analyze_interface, summarize_interface
from src.bsa import calculate_buried_surface_area
from src.numbering import number_antibody_chain, annotate_contacts_with_cdr, summarize_cdr_contribution


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--pdb", default="1N8Z.pdb")
    parser.add_argument("--out", default="results")
    args = parser.parse_args()

    pdb_path = Path(args.pdb)
    if not pdb_path.exists():
        url = "https://files.rcsb.org/download/1N8Z.pdb"
        request = urllib.request.Request(url, headers={"User-Agent": "AntibodyInterfaceAnalyzer/0.2"})
        with urllib.request.urlopen(request, timeout=30) as response:
            pdb_path.write_bytes(response.read())

    structure = PDBParser(QUIET=True).get_structure("1N8Z", str(pdb_path))
    model = next(structure.get_models())
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    contacts = analyze_interface(model, ["A", "B"], "C", 5.0)
    bsa = calculate_buried_surface_area(model, ["A", "B"], "C")
    light_map = number_antibody_chain(model["A"], "A", scheme="imgt", cdr_definition="imgt")
    heavy_map = number_antibody_chain(model["B"], "B", scheme="imgt", cdr_definition="imgt")
    mapping = pd.concat([light_map, heavy_map], ignore_index=True)
    annotated = annotate_contacts_with_cdr(contacts, mapping)
    cdr_summary = summarize_cdr_contribution(annotated)

    contacts.to_csv(out / "1N8Z_contacts_5A.csv", index=False)
    mapping.to_csv(out / "1N8Z_imgt_mapping.csv", index=False)
    annotated.to_csv(out / "1N8Z_contacts_with_cdr.csv", index=False)
    cdr_summary.to_csv(out / "1N8Z_cdr_summary.csv", index=False)
    summary = {
        "pdb_id": "1N8Z",
        "cutoff_A": 5.0,
        "geometric_summary": summarize_interface(contacts),
        "bsa": bsa,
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
