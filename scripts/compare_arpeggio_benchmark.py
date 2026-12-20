#!/usr/bin/env python3
"""Compare project residue contacts with independent Arpeggio atom contacts.

Arpeggio JSON must be generated on the same mmCIF structure used by the
project analysis. Only direct protein-protein contacts between the configured
antibody and antigen author chain IDs are retained.
"""
from __future__ import annotations

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path


def residue_number(value: str) -> int:
    """Extract the author residue number from values such as 'GLY 103'."""
    return int(value.strip().split()[-1])


def load_project_pairs(path: Path) -> set[tuple[str, int, str, int]]:
    with path.open(newline="") as handle:
        rows = csv.DictReader(handle)
        required = {
            "antibody_chain", "antibody_residue",
            "antigen_chain", "antigen_residue",
        }
        missing = required - set(rows.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing columns {sorted(missing)}")
        return {
            (
                row["antibody_chain"].strip(),
                residue_number(row["antibody_residue"]),
                row["antigen_chain"].strip(),
                residue_number(row["antigen_residue"]),
            )
            for row in rows
        }


def load_arpeggio(
    path: Path,
    antibody_chains: set[str],
    antigen_chain: str,
    cutoff: float,
) -> tuple[set, set, Counter, dict]:
    records = json.loads(path.read_text())
    residue_pairs = set()
    atom_pairs = set()
    category_rows = Counter()
    category_residue_pairs: dict[str, set] = defaultdict(set)

    for record in records:
        begin, end = record["bgn"], record["end"]
        if begin.get("label_comp_type") != "P" or end.get("label_comp_type") != "P":
            continue
        if float(record["distance"]) > cutoff:
            continue

        if begin["auth_asym_id"] in antibody_chains and end["auth_asym_id"] == antigen_chain:
            antibody, antigen = begin, end
        elif end["auth_asym_id"] in antibody_chains and begin["auth_asym_id"] == antigen_chain:
            antibody, antigen = end, begin
        else:
            continue

        antibody_residue = (
            antibody["auth_asym_id"],
            int(antibody["auth_seq_id"]),
            antibody.get("pdbx_PDB_ins_code", " "),
            antibody["label_comp_id"],
        )
        antigen_residue = (
            antigen["auth_asym_id"],
            int(antigen["auth_seq_id"]),
            antigen.get("pdbx_PDB_ins_code", " "),
            antigen["label_comp_id"],
        )
        residue_pair = (antibody_residue, antigen_residue)
        residue_pairs.add(residue_pair)
        atom_pairs.add((
            *antibody_residue, antibody["auth_atom_id"],
            *antigen_residue, antigen["auth_atom_id"],
        ))
        for category in record.get("contact", []):
            category_rows[category] += 1
            category_residue_pairs[category].add(residue_pair)

    compact_pairs = {
        (ab[0], ab[1], ag[0], ag[1])
        for ab, ag in residue_pairs
    }
    details = {
        "antibody_residues": len({pair[0] for pair in residue_pairs}),
        "antigen_residues": len({pair[1] for pair in residue_pairs}),
        "category_atom_pair_rows": dict(sorted(category_rows.items())),
        "category_residue_pair_counts": {
            key: len(value)
            for key, value in sorted(category_residue_pairs.items())
        },
    }
    return compact_pairs, atom_pairs, category_rows, details


def compare_case(
    pdb_id: str,
    project_csv: Path,
    arpeggio_json: Path,
    antibody_chains: set[str],
    antigen_chain: str,
    cutoff: float,
) -> dict:
    project_pairs = load_project_pairs(project_csv)
    arpeggio_pairs, arpeggio_atoms, categories, details = load_arpeggio(
        arpeggio_json, antibody_chains, antigen_chain, cutoff
    )
    only_project = sorted(project_pairs - arpeggio_pairs)
    only_arpeggio = sorted(arpeggio_pairs - project_pairs)
    result = {
        "pdb_id": pdb_id,
        "cutoff_A": cutoff,
        "project_residue_pairs": len(project_pairs),
        "arpeggio_residue_pairs": len(arpeggio_pairs),
        "project_only_residue_pairs": only_project,
        "arpeggio_only_residue_pairs": only_arpeggio,
        "residue_pair_sets_identical": not only_project and not only_arpeggio,
        "arpeggio_unique_atom_pairs": len(arpeggio_atoms),
        **details,
    }
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", type=Path, required=True,
                        help="Directory containing PDB_ID/PDB_ID_contacts_5A.csv")
    parser.add_argument("--arpeggio-root", type=Path, required=True,
                        help="Directory containing PDB_ID.json Arpeggio outputs")
    parser.add_argument("--output", type=Path, default=Path("arpeggio_comparison.json"))
    parser.add_argument("--cutoff", type=float, default=5.0)
    args = parser.parse_args()

    cases = [
        ("1N8Z", {"A", "B"}, "C"),
        ("3WD5", {"L", "H"}, "A"),
    ]
    results = []
    for pdb_id, antibody_chains, antigen_chain in cases:
        results.append(compare_case(
            pdb_id,
            args.project_root / pdb_id / f"{pdb_id}_contacts_5A.csv",
            args.arpeggio_root / pdb_id / f"{pdb_id}.json",
            antibody_chains,
            antigen_chain,
            args.cutoff,
        ))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(results, indent=2) + "\n")
    for result in results:
        print(
            f"{result['pdb_id']}: "
            f"{result['project_residue_pairs']} project / "
            f"{result['arpeggio_residue_pairs']} Arpeggio residue pairs; "
            f"{result['arpeggio_unique_atom_pairs']} Arpeggio atom pairs; "
            f"identical={result['residue_pair_sets_identical']}"
        )
    print(f"Detailed report: {args.output}")


if __name__ == "__main__":
    main()
