"""Chemically informed, distance-based interaction descriptors for protein interfaces.

Hydrogen atoms are excluded from the current analysis, so hydrogen-bond results
are always distance-only candidates and are never angle-validated. Salt bridges
and hydrophobic contacts are geometric classifications, not interaction energies.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .structure import protein_residues, residue_label

INTERACTION_COLUMNS = [
    "interaction_type", "antibody_chain", "antibody_residue",
    "antigen_chain", "antigen_residue", "minimum_distance_A",
    "atom_pairs_within_cutoff", "geometry_evidence",
]

# Atom-name definitions are intentionally conservative and limited to common
# standard amino-acid side chains plus peptide backbone atoms.
_BASIC_DONORS = {
    "ARG": {"NE", "NH1", "NH2"}, "ASN": {"ND2"}, "GLN": {"NE2"},
    "LYS": {"NZ"}, "TRP": {"NE1"},
    "SER": {"OG"}, "THR": {"OG1"}, "TYR": {"OH"},
}
_ACIDIC_ACCEPTORS = {
    "ASP": {"OD1", "OD2"}, "GLU": {"OE1", "OE2"},
}
_SIDECHAIN_ACCEPTORS = {
    "ASP": {"OD1", "OD2"}, "GLU": {"OE1", "OE2"},
    "ASN": {"OD1"}, "GLN": {"OE1"},
    "SER": {"OG"},
    "THR": {"OG1"}, "TYR": {"OH"},
}
_HYDROPHOBIC_CARBONS = {
    "ALA": {"CB"}, "VAL": {"CB", "CG1", "CG2"},
    "LEU": {"CB", "CG", "CD1", "CD2"},
    "ILE": {"CB", "CG1", "CG2", "CD1"},
    "MET": {"CB", "CG", "CE"}, "PRO": {"CB", "CG", "CD"},
    "PHE": {"CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "TRP": {"CB", "CG", "CD1", "CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
    "TYR": {"CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
}


def _atom_name(atom):
    return atom.get_name().strip()


def _is_hbond_donor(residue, atom):
    name, resname = _atom_name(atom), residue.resname
    if name == "N":
        return resname != "PRO"
    return name in _BASIC_DONORS.get(resname, set())


def _is_hbond_acceptor(residue, atom):
    name, resname = _atom_name(atom), residue.resname
    if name in {"O", "OXT"}:
        return True
    return name in _SIDECHAIN_ACCEPTORS.get(resname, set())


def _is_acidic_acceptor(residue, atom):
    return _atom_name(atom) in _ACIDIC_ACCEPTORS.get(residue.resname, set())


def _is_basic_positive_atom(residue, atom):
    # Arg and Lys side chains are treated as positively charged. Histidine is
    # excluded because its charge depends strongly on local pH/environment.
    positive_atoms = {
        "ARG": {"NE", "NH1", "NH2"},
        "LYS": {"NZ"},
    }
    return _atom_name(atom) in positive_atoms.get(residue.resname, set())


def _is_hydrophobic_carbon(residue, atom):
    return (
        atom.element.upper() == "C"
        and _atom_name(atom) in _HYDROPHOBIC_CARBONS.get(residue.resname, set())
    )


def _aggregate_pair(kind, ab_chain, ab_res, ag_chain, ag_res,
                    ab_atoms, ag_atoms, cutoff, predicate_ab, predicate_ag,
                    evidence):
    selected_ab = [a for a in ab_atoms if predicate_ab(ab_res, a)]
    selected_ag = [a for a in ag_atoms if predicate_ag(ag_res, a)]
    if not selected_ab or not selected_ag:
        return None
    xyz_ab = np.asarray([a.coord for a in selected_ab], dtype=float)
    xyz_ag = np.asarray([a.coord for a in selected_ag], dtype=float)
    distances = np.linalg.norm(xyz_ab[:, None, :] - xyz_ag[None, :, :], axis=2)
    within = distances <= cutoff
    if not within.any():
        return None
    return {
        "interaction_type": kind,
        "antibody_chain": ab_chain,
        "antibody_residue": residue_label(ab_res),
        "antigen_chain": ag_chain,
        "antigen_residue": residue_label(ag_res),
        "minimum_distance_A": round(float(distances.min()), 3),
        "atom_pairs_within_cutoff": int(within.sum()),
        "geometry_evidence": evidence,
    }



def _aggregate_bidirectional_pair(kind, ab_chain, ab_res, ag_chain, ag_res,
                                  ab_atoms, ag_atoms, cutoff,
                                  predicate_donor, predicate_acceptor,
                                  evidence_forward, evidence_reverse):
    """Aggregate both donor/acceptor orientations without double-counting atom pairs."""
    donor_ab = [a for a in ab_atoms if predicate_donor(ab_res, a)]
    acceptor_ab = [a for a in ab_atoms if predicate_acceptor(ab_res, a)]
    donor_ag = [a for a in ag_atoms if predicate_donor(ag_res, a)]
    acceptor_ag = [a for a in ag_atoms if predicate_acceptor(ag_res, a)]

    # Store atom-pair identities so a pair qualifying in both orientations
    # (e.g. two hydroxyl oxygens) is counted only once.
    qualifying = {}
    orientations = set()
    for donors, acceptors, orientation, donor_res, acceptor_res in (
        (donor_ab, acceptor_ag, "forward", ab_res, ag_res),
        (donor_ag, acceptor_ab, "reverse", ag_res, ab_res),
    ):
        for donor in donors:
            for acceptor in acceptors:
                distance = float(np.linalg.norm(donor.coord - acceptor.coord))
                if distance <= cutoff:
                    key = tuple(sorted((id(donor), id(acceptor))))
                    qualifying[key] = min(distance, qualifying.get(key, float("inf")))
                    orientations.add(orientation)

    if not qualifying:
        return None
    evidence = []
    if "forward" in orientations:
        evidence.append(evidence_forward)
    if "reverse" in orientations:
        evidence.append(evidence_reverse)
    return {
        "interaction_type": kind,
        "antibody_chain": ab_chain,
        "antibody_residue": residue_label(ab_res),
        "antigen_chain": ag_chain,
        "antigen_residue": residue_label(ag_res),
        "minimum_distance_A": round(min(qualifying.values()), 3),
        "atom_pairs_within_cutoff": len(qualifying),
        "geometry_evidence": "; ".join(evidence),
    }

def analyze_chemical_interactions(model, antibody_chains: list[str],
                                  antigen_chain: str) -> pd.DataFrame:
    """Identify candidate H-bonds, salt bridges and hydrophobic contacts.

    Cutoffs: H-bond donor–acceptor heavy-atom distance <=3.5 Å;
    salt-bridge charged-atom distance <=4.0 Å; hydrophobic side-chain
    carbon distance <=4.5 Å.

    Hydrogen atoms are excluded by the structure-selection layer, even when
    present in the input PDB. H-bonds are therefore always distance-only
    donor–acceptor candidates, not angle-validated hydrogen bonds. Histidine
    side-chain donor/acceptor atoms are excluded because the tautomer state
    is not assigned from the structure environment.
    """
    if not antibody_chains or len(set(antibody_chains)) != len(antibody_chains):
        raise ValueError("Provide unique antibody chain IDs.")
    if antigen_chain in antibody_chains:
        raise ValueError("Antibody and antigen chains must be different.")
    available = {c.id for c in model.get_chains()}
    missing = (set(antibody_chains) | {antigen_chain}) - available
    if missing:
        raise ValueError(f"Chain(s) not found: {', '.join(sorted(missing))}")

    antigen_residues = list(protein_residues(model[antigen_chain]))
    rows = []
    for chain_id in antibody_chains:
        for ab_res, ab_atoms in protein_residues(model[chain_id]):
            for ag_res, ag_atoms in antigen_residues:
                # Hydrogen atoms are excluded by protein_residues(), so only
                # donor-acceptor distance can be evaluated; D-H-A angles are
                # not available, even if the PDB contains hydrogen atoms.
                hbond = _aggregate_bidirectional_pair(
                    "hydrogen_bond_candidate", chain_id, ab_res,
                    antigen_chain, ag_res, ab_atoms, ag_atoms, 3.5,
                    _is_hbond_donor, _is_hbond_acceptor,
                    "donor on antibody; donor_acceptor_distance_only; no hydrogen-angle validation",
                    "donor on antigen; donor_acceptor_distance_only; no hydrogen-angle validation",
                )
                if hbond:
                    rows.append(hbond)

                salt = _aggregate_bidirectional_pair(
                    "salt_bridge_candidate", chain_id, ab_res,
                    antigen_chain, ag_res, ab_atoms, ag_atoms, 4.0,
                    _is_basic_positive_atom, _is_acidic_acceptor,
                    "basic group on antibody; basic_N_to_acidic_O_distance",
                    "basic group on antigen; acidic_O_to_basic_N_distance",
                )
                if salt:
                    rows.append(salt)

                hydro = _aggregate_pair(
                    "hydrophobic_contact", chain_id, ab_res,
                    antigen_chain, ag_res, ab_atoms, ag_atoms, 4.5,
                    _is_hydrophobic_carbon, _is_hydrophobic_carbon,
                    "sidechain_carbon_distance",
                )
                if hydro:
                    rows.append(hydro)

    if not rows:
        return pd.DataFrame(columns=INTERACTION_COLUMNS)
    return pd.DataFrame(rows, columns=INTERACTION_COLUMNS).sort_values(
        ["interaction_type", "minimum_distance_A", "antibody_chain"]
    ).reset_index(drop=True)


def summarize_chemical_interactions(interactions: pd.DataFrame) -> dict:
    """Count candidate residue pairs by descriptor; not interaction energies."""
    if interactions.empty:
        return {kind: 0 for kind in (
            "hydrogen_bond_candidate", "salt_bridge_candidate", "hydrophobic_contact"
        )}
    return {
        str(kind): int(count)
        for kind, count in interactions.groupby("interaction_type").size().items()
    }


def annotate_interactions_with_cdr(interactions: pd.DataFrame,
                                   residue_mapping: pd.DataFrame) -> pd.DataFrame:
    """Attach antibody IMGT CDR/framework labels to chemical interaction rows."""
    if interactions.empty:
        return interactions.copy()
    required = {"antibody_chain", "antibody_residue"}
    if not required.issubset(interactions.columns):
        raise ValueError(f"Interactions table must contain columns: {sorted(required)}")
    if residue_mapping.empty:
        raise ValueError("Residue mapping is empty.")
    annotated = interactions.merge(
        residue_mapping[["antibody_chain", "pdb_residue", "imgt_position", "region"]],
        left_on=["antibody_chain", "antibody_residue"],
        right_on=["antibody_chain", "pdb_residue"],
        how="left", validate="many_to_one",
    ).drop(columns=["pdb_residue"])
    if annotated["region"].isna().any():
        missing = annotated.loc[
            annotated["region"].isna(), ["antibody_chain", "antibody_residue"]
        ].drop_duplicates()
        labels = ", ".join(
            f"{row.antibody_chain}:{row.antibody_residue}" for row in missing.itertuples()
        )
        raise ValueError(f"Some interaction residues could not be mapped to IMGT: {labels}")
    return annotated


def summarize_chemical_interactions_by_region(annotated: pd.DataFrame) -> pd.DataFrame:
    """Count interaction residue pairs and unique antibody residues by CDR/region."""
    columns = ["region", "interaction_type", "unique_antibody_residues",
               "residue_pair_interactions"]
    if annotated.empty:
        return pd.DataFrame(columns=columns)
    required = {"region", "interaction_type", "antibody_chain", "antibody_residue"}
    if not required.issubset(annotated.columns):
        raise ValueError(f"Annotated interactions must contain columns: {sorted(required)}")
    grouped = annotated.groupby(["region", "interaction_type"], dropna=False)
    pairs = grouped.size().rename("residue_pair_interactions")
    residues = (
        annotated[["region", "interaction_type", "antibody_chain", "antibody_residue"]]
        .drop_duplicates()
        .groupby(["region", "interaction_type"], dropna=False)
        .size()
        .rename("unique_antibody_residues")
    )
    return pd.concat([residues, pairs], axis=1).reset_index()[columns].sort_values(
        ["region", "interaction_type"]
    ).reset_index(drop=True)
