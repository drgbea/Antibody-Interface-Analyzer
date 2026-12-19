"""Solvent-accessible surface area and buried interface area calculations."""
from __future__ import annotations

from copy import deepcopy
import numpy as np
from Bio.PDB.SASA import ShrakeRupley

from .structure import protein_residues


def _protein_model(model, keep_chains: set[str]):
    """Copy selected chains and retain standard amino-acid residues only."""
    copied = deepcopy(model)
    for chain in list(copied.get_chains()):
        if chain.id not in keep_chains:
            copied.detach_child(chain.id)
            continue
        # Retain exactly the same standard amino-acid residues used by the
        # SASA summation. Otherwise an unusual non-protein residue with a
        # blank hetero flag could occlude the protein surface without being
        # counted in the returned SASA.
        protein_ids = {residue.id for residue, _ in protein_residues(chain)}
        for residue in list(chain.get_residues()):
            if residue.id not in protein_ids:
                chain.detach_child(residue.id)
    return copied


def _calculate_protein_sasa(model, chain_ids: set[str], probe_radius: float,
                            n_points: int) -> float:
    isolated = _protein_model(model, chain_ids)
    if not any(True for _ in isolated.get_chains()):
        raise ValueError("No selected protein chains were found")
    ShrakeRupley(probe_radius=probe_radius, n_points=n_points).compute(
        isolated, level="R"
    )
    return float(sum(
        residue.sasa
        for chain in isolated.get_chains()
        for residue, _ in protein_residues(chain)
    ))


def calculate_buried_surface_area(model, antibody_chains: list[str],
                                  antigen_chain: str, probe_radius: float = 1.4,
                                  n_points: int = 100) -> dict[str, float]:
    """Calculate protein SASA loss upon complex formation.

    total_buried_area_A2 = SASA(antibody alone) + SASA(antigen alone)
                           - SASA(complex)
    interface_bsa_A2 is half of the total buried area, a common
    per-interface convention for a two-partner complex.

    Only standard amino-acid residues in the selected chains are included.
    Glycans, ligands, waters, ions, and other non-protein entities are excluded.
    """
    if not antibody_chains:
        raise ValueError("At least one antibody chain must be selected")
    if len(set(antibody_chains)) != len(antibody_chains):
        raise ValueError("Antibody chain IDs must be unique")
    if antigen_chain in antibody_chains:
        raise ValueError("Antibody and antigen chains must be different")
    if not np.isfinite(probe_radius) or probe_radius <= 0:
        raise ValueError("probe_radius must be a finite number greater than zero")
    if not isinstance(n_points, int) or n_points < 20:
        raise ValueError("n_points must be an integer of at least 20")

    available = {chain.id for chain in model.get_chains()}
    requested = set(antibody_chains) | {antigen_chain}
    missing = requested - available
    if missing:
        raise ValueError(f"Chain(s) not found in structure: {', '.join(sorted(missing))}")

    antibody_ids = set(antibody_chains)
    antigen_ids = {antigen_chain}
    complex_ids = antibody_ids | antigen_ids

    antibody_sasa = _calculate_protein_sasa(
        model, antibody_ids, probe_radius, n_points
    )
    antigen_sasa = _calculate_protein_sasa(
        model, antigen_ids, probe_radius, n_points
    )
    complex_sasa = _calculate_protein_sasa(
        model, complex_ids, probe_radius, n_points
    )

    total_buried = antibody_sasa + antigen_sasa - complex_sasa
    # Small negative values can arise from numerical surface sampling.
    if total_buried < 0 and abs(total_buried) < 1e-6:
        total_buried = 0.0
    return {
        "antibody_sasa_A2": antibody_sasa,
        "antigen_sasa_A2": antigen_sasa,
        "complex_sasa_A2": complex_sasa,
        "total_buried_area_A2": total_buried,
        "interface_bsa_A2": total_buried / 2.0,
        "probe_radius_A": float(probe_radius),
        "n_points": int(n_points),
    }
