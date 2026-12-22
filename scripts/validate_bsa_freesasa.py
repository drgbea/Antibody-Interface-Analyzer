#!/usr/bin/env python3
"""Reproduce the matched-radii FreeSASA validation of protein-only interface BSA.

RDKit (with rdFreeSASA) is an optional validation dependency; it is not part
of the main application requirements.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import warnings
from io import StringIO
from pathlib import Path

from Bio import __version__ as biopython_version
from Bio.PDB import PDBIO, PDBParser, Select
from Bio.PDB.SASA import ATOMIC_RADII, ShrakeRupley
from rdkit import Chem, rdBase
from rdkit.Chem import rdFreeSASA

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src.structure import protein_residues  # noqa: E402


def _selected_pdb_block(model, chain_ids: set[str]) -> tuple[str, int, int]:
    """Serialize exactly the standard amino-acid heavy atoms used by the app."""
    selected_residues = []
    expected_atom_count = 0
    available = {chain.id for chain in model.get_chains()}
    missing = chain_ids - available
    if missing:
        raise ValueError(f"Chain(s) not found in structure: {', '.join(sorted(missing))}")

    for chain in model.get_chains():
        if chain.id in chain_ids:
            for residue, atoms in protein_residues(chain):
                selected_residues.append(residue)
                expected_atom_count += len(atoms)

    class ExactSelection(Select):
        def accept_chain(self, chain):
            return chain.id in chain_ids

        def accept_residue(self, residue):
            return any(residue is selected for selected in selected_residues)

        def accept_atom(self, atom):
            return atom.element.upper() not in {"H", "D"}

    output = StringIO()
    writer = PDBIO()
    writer.set_structure(model)
    writer.save(output, ExactSelection())
    return output.getvalue(), len(selected_residues), expected_atom_count


def _freesasa_area(model, chain_ids: set[str], probe_radius: float) -> dict:
    pdb_block, residue_count, expected_atoms = _selected_pdb_block(model, chain_ids)
    molecule = Chem.MolFromPDBBlock(
        pdb_block, sanitize=False, removeHs=True, proximityBonding=False
    )
    if molecule is None:
        raise ValueError(f"RDKit could not parse selected chains: {sorted(chain_ids)}")
    if molecule.GetNumAtoms() != expected_atoms:
        raise ValueError(
            "RDKit atom count differs from selected Bio.PDB heavy atoms "
            f"({molecule.GetNumAtoms()} vs {expected_atoms})"
        )

    radii = []
    for atom in molecule.GetAtoms():
        element = atom.GetSymbol().upper()
        if element not in ATOMIC_RADII:
            raise ValueError(f"No Biopython ATOMIC_RADII value for element {element}")
        radii.append(float(ATOMIC_RADII[element]))

    options = rdFreeSASA.SASAOpts()
    options.algorithm = rdFreeSASA.LeeRichards
    options.probeRadius = float(probe_radius)
    area = rdFreeSASA.CalcSASA(molecule, radii, opts=options)
    return {
        "sasa_A2": float(area),
        "standard_amino_acid_residues": residue_count,
        "heavy_atoms": molecule.GetNumAtoms(),
    }


def _biopython_area(model, chain_ids: set[str], probe_radius: float,
                    n_points: int) -> float:
    from copy import deepcopy

    isolated = deepcopy(model)
    for chain in list(isolated.get_chains()):
        if chain.id not in chain_ids:
            isolated.detach_child(chain.id)
            continue
        valid_ids = {residue.id for residue, _ in protein_residues(chain)}
        for residue in list(chain.get_residues()):
            if residue.id not in valid_ids:
                chain.detach_child(residue.id)
    ShrakeRupley(probe_radius=probe_radius, n_points=n_points).compute(
        isolated, level="R"
    )
    return float(sum(
        residue.sasa
        for chain in isolated.get_chains()
        for residue, _ in protein_residues(chain)
    ))


def validate(pdb_path: Path, antibody_chains: list[str], antigen_chain: str,
             probe_radius: float = 1.4, n_points: int = 500) -> dict:
    if not antibody_chains or len(set(antibody_chains)) != len(antibody_chains):
        raise ValueError("Provide one or more unique antibody chain IDs")
    if antigen_chain in antibody_chains:
        raise ValueError("Antigen chain must differ from antibody chains")
    if probe_radius <= 0:
        raise ValueError("Probe radius must be greater than zero")
    if n_points < 20:
        raise ValueError("Biopython n_points must be at least 20")

    structure = PDBParser(QUIET=True).get_structure(pdb_path.stem, str(pdb_path))
    models = list(structure.get_models())
    if not models:
        raise ValueError("PDB file does not contain a coordinate model")
    if len(models) > 1:
        warnings.warn("Multiple coordinate models found; analyzing the first only")

    model = models[0]
    antibody_ids = set(antibody_chains)
    antigen_ids = {antigen_chain}
    complex_ids = antibody_ids | antigen_ids

    free = {
        "antibody": _freesasa_area(model, antibody_ids, probe_radius),
        "antigen": _freesasa_area(model, antigen_ids, probe_radius),
        "complex": _freesasa_area(model, complex_ids, probe_radius),
    }
    free_bsa = (
        free["antibody"]["sasa_A2"] + free["antigen"]["sasa_A2"]
        - free["complex"]["sasa_A2"]
    ) / 2.0

    bio = {
        "antibody_sasa_A2": _biopython_area(model, antibody_ids, probe_radius, n_points),
        "antigen_sasa_A2": _biopython_area(model, antigen_ids, probe_radius, n_points),
        "complex_sasa_A2": _biopython_area(model, complex_ids, probe_radius, n_points),
    }
    bio_bsa = (
        bio["antibody_sasa_A2"] + bio["antigen_sasa_A2"]
        - bio["complex_sasa_A2"]
    ) / 2.0

    return {
        "input": {
            "pdb": str(pdb_path),
            "sha256": hashlib.sha256(pdb_path.read_bytes()).hexdigest(),
            "coordinate_models": len(models),
            "selected_model_index": 0,
            "antibody_chains": antibody_chains,
            "antigen_chain": antigen_chain,
            "probe_radius_A": probe_radius,
        },
        "selection": {
            "antibody": free["antibody"],
            "antigen": free["antigen"],
            "complex": free["complex"],
            "filter": "standard amino acids; non-hydrogen atoms; selected chains only",
        },
        "software": {
            "biopython": biopython_version,
            "rdkit": rdBase.rdkitVersion,
            "freesasa_algorithm": "Lee-Richards",
            "matched_atomic_radii": "Bio.PDB.SASA.ATOMIC_RADII",
        },
        "biopython_shrake_rupley": {
            **bio,
            "probe_radius_A": probe_radius,
            "n_points_per_atom": n_points,
            "interface_bsa_A2": bio_bsa,
        },
        "rdkit_freesasa_lee_richards": {
            "antibody_sasa_A2": free["antibody"]["sasa_A2"],
            "antigen_sasa_A2": free["antigen"]["sasa_A2"],
            "complex_sasa_A2": free["complex"]["sasa_A2"],
            "interface_bsa_A2": free_bsa,
        },
        "comparison": {
            "difference_A2": free_bsa - bio_bsa,
            "difference_percent_vs_biopython": (
                100.0 * (free_bsa - bio_bsa) / bio_bsa if bio_bsa else None
            ),
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdb", required=True, type=Path)
    parser.add_argument("--antibody-chains", required=True, nargs="+")
    parser.add_argument("--antigen-chain", required=True)
    parser.add_argument("--probe-radius", type=float, default=1.4)
    parser.add_argument("--n-points", type=int, default=500)
    parser.add_argument("--output", type=Path, help="Optional JSON report path")
    args = parser.parse_args()
    if not args.pdb.is_file():
        parser.error(f"PDB file not found: {args.pdb}")
    try:
        result = validate(
            args.pdb, args.antibody_chains, args.antigen_chain,
            args.probe_radius, args.n_points
        )
    except (ValueError, OSError) as error:
        parser.error(str(error))

    rendered = json.dumps(result, indent=2)
    print(rendered)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(rendered + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
