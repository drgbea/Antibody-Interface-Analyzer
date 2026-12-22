#!/usr/bin/env python3
"""Independent BSA cross-check: Biopython Shrake-Rupley vs RDKit FreeSASA.

Only standard amino-acid residues and heavy atoms are retained. The selected
alternate location is the one chosen by Bio.PDB. No hydrogens are added.
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
from pathlib import Path

from Bio.PDB import PDBParser
from Bio.PDB.SASA import ATOMIC_RADII, ShrakeRupley
from Bio.SeqUtils import seq1
from rdkit import Chem
from rdkit.Chem import rdFreeSASA


def selected_atoms(chain):
    """Return heavy atoms from standard amino-acid residues."""
    atoms = []
    for residue in chain.get_residues():
        if residue.id[0] != " " or seq1(residue.resname) == "X":
            continue
        atoms.extend(
            atom for atom in residue.get_atoms()
            if atom.element.strip().upper() not in {"H", "D"}
        )
    return atoms


def filtered_model(model, chain_ids):
    """Deep-copy a model, retaining only selected standard protein residues."""
    result = copy.deepcopy(model)
    for chain in list(result.get_chains()):
        if chain.id not in chain_ids:
            result.detach_child(chain.id)
            continue
        for residue in list(chain.get_residues()):
            if residue.id[0] != " " or seq1(residue.resname) == "X":
                chain.detach_child(residue.id)
                continue
            for atom in list(residue.get_atoms()):
                if atom.element.strip().upper() in {"H", "D"}:
                    residue.detach_child(atom.id)
    return result


def biopython_sasa(model, chain_ids, probe_radius, n_points):
    entity = filtered_model(model, chain_ids)
    atoms = list(entity.get_atoms())
    if not atoms:
        raise ValueError(f"No standard amino-acid heavy atoms in chains {sorted(chain_ids)}")
    ShrakeRupley(probe_radius=probe_radius, n_points=n_points).compute(
        entity, level="A"
    )
    return float(sum(atom.sasa for atom in atoms))


def rdkit_molecule(atoms):
    """Build a coordinate-only RDKit molecule and matched Biopython radii."""
    editable = Chem.RWMol()
    conformer = Chem.Conformer(len(atoms))
    radii = []
    for index, atom in enumerate(atoms):
        element = atom.element.strip().upper()
        if element not in ATOMIC_RADII:
            raise ValueError(f"No Biopython atomic radius for element {element!r}")
        rd_atom = Chem.Atom(element.capitalize())
        editable.AddAtom(rd_atom)
        x, y, z = (float(value) for value in atom.coord)
        conformer.SetAtomPosition(index, (x, y, z))
        radii.append(float(ATOMIC_RADII[element]))
    molecule = editable.GetMol()
    molecule.AddConformer(conformer, assignId=True)
    return molecule, radii


def freesasa_sasa(model, chain_ids, probe_radius):
    atoms = [
        atom
        for chain in model.get_chains() if chain.id in chain_ids
        for atom in selected_atoms(chain)
    ]
    if not atoms:
        raise ValueError(f"No standard amino-acid heavy atoms in chains {sorted(chain_ids)}")
    molecule, radii = rdkit_molecule(atoms)
    options = rdFreeSASA.SASAOpts()
    options.algorithm = rdFreeSASA.SASAAlgorithm.LeeRichards
    options.probeRadius = float(probe_radius)
    return float(rdFreeSASA.CalcSASA(molecule, radii, opts=options))


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def calculate(model, antibody_chains, antigen_chain, probe_radius, n_points):
    antibody = set(antibody_chains)
    antigen = {antigen_chain}
    complex_chains = antibody | antigen
    available = {chain.id for chain in model.get_chains()}
    missing = complex_chains - available
    if missing:
        raise ValueError(f"Missing chain(s): {', '.join(sorted(missing))}")

    result = {}
    for method, calculator in (
        ("biopython_shrake_rupley", biopython_sasa),
        ("rdkit_freesasa_lee_richards", freesasa_sasa),
    ):
        kwargs = {"probe_radius": probe_radius}
        if method == "biopython_shrake_rupley":
            kwargs["n_points"] = n_points
        ab = calculator(model, antibody, **kwargs)
        ag = calculator(model, antigen, **kwargs)
        complex_area = calculator(model, complex_chains, **kwargs)
        total_buried = ab + ag - complex_area
        result[method] = {
            "antibody_sasa_A2": ab,
            "antigen_sasa_A2": ag,
            "complex_sasa_A2": complex_area,
            "total_buried_area_A2": total_buried,
            "interface_bsa_A2": total_buried / 2.0,
        }
    biopython_bsa = result["biopython_shrake_rupley"]["interface_bsa_A2"]
    freesasa_bsa = result["rdkit_freesasa_lee_richards"]["interface_bsa_A2"]
    difference = freesasa_bsa - biopython_bsa
    result["comparison"] = {
        "difference_A2": difference,
        "difference_percent_vs_biopython": (
            100.0 * difference / biopython_bsa if biopython_bsa else None
        ),
    }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdb", required=True, type=Path)
    parser.add_argument("--antibody-chains", required=True,
                        help="Comma-separated chain IDs, e.g. A,B")
    parser.add_argument("--antigen-chain", required=True)
    parser.add_argument("--probe-radius", type=float, default=1.4)
    parser.add_argument("--n-points", type=int, default=500,
                        help="Biopython Shrake-Rupley points per atom (default: 500)")
    parser.add_argument("--expected-sha256")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()

    if not args.pdb.is_file():
        parser.error(f"PDB file does not exist: {args.pdb}")
    actual_sha = sha256(args.pdb)
    if args.expected_sha256 and actual_sha.lower() != args.expected_sha256.lower():
        parser.error(
            f"SHA-256 mismatch for {args.pdb}: expected {args.expected_sha256}, got {actual_sha}"
        )
    antibody_chains = [item.strip() for item in args.antibody_chains.split(",") if item.strip()]
    if not antibody_chains or len(set(antibody_chains)) != len(antibody_chains):
        parser.error("--antibody-chains must contain unique, non-empty chain IDs")
    if args.antigen_chain in antibody_chains:
        parser.error("The antigen chain must differ from antibody chains")
    if args.probe_radius <= 0 or args.n_points < 20:
        parser.error("Probe radius must be positive and n-points must be at least 20")

    structure = PDBParser(QUIET=True).get_structure(args.pdb.stem, str(args.pdb))
    models = list(structure.get_models())
    if not models:
        parser.error("PDB contains no coordinate model")
    model = models[0]
    calculations = calculate(
        model, antibody_chains, args.antigen_chain, args.probe_radius, args.n_points
    )
    output = {
        "input": {
            "pdb": str(args.pdb),
            "sha256": actual_sha,
            "coordinate_model_count": len(models),
            "analyzed_model_index_zero_based": 0,
            "antibody_chains": antibody_chains,
            "antigen_chain": args.antigen_chain,
            "probe_radius_A": args.probe_radius,
            "biopython_n_points": args.n_points,
            "residue_selection": "standard amino acids only",
            "atom_selection": "heavy atoms only",
            "alternate_locations": "Bio.PDB selected conformer",
        },
        "results": calculations,
    }
    rendered = json.dumps(output, indent=2)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(rendered + "\n", encoding="utf-8")
    print(rendered)


if __name__ == "__main__":
    main()
