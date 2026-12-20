import unittest
import numpy as np
import pandas as pd
from Bio.PDB import Structure, Model, Chain, Residue, Atom

from src.interactions import (
    analyze_chemical_interactions, summarize_chemical_interactions,
    annotate_interactions_with_cdr, summarize_chemical_interactions_by_region,
)


def add_atom(residue, name, element, xyz, serial):
    atom = Atom.Atom(name, np.array(xyz, dtype=float), 0.0, 1.0, " ", f"{name:>4}", serial, element=element)
    residue.add(atom)


def make_residue(name, number, atoms):
    residue = Residue.Residue((" ", number, " "), name, " ")
    for i, (atom_name, element, xyz) in enumerate(atoms, 1):
        add_atom(residue, atom_name, element, xyz, i)
    return residue


def make_model(ab_residue, ag_residue):
    structure = Structure.Structure("test")
    model = Model.Model(0)
    structure.add(model)
    ab, ag = Chain.Chain("H"), Chain.Chain("A")
    ab.add(ab_residue)
    ag.add(ag_residue)
    model.add(ab)
    model.add(ag)
    return model


class ChemicalInteractionTests(unittest.TestCase):
    def test_salt_bridge_candidate(self):
        # Lys NZ and Asp OD1 are 3.0 Å apart.
        model = make_model(
            make_residue("LYS", 1, [("NZ", "N", [0, 0, 0])]),
            make_residue("ASP", 2, [("OD1", "O", [3, 0, 0])]),
        )
        result = analyze_chemical_interactions(model, ["H"], "A")
        salt = result[result.interaction_type == "salt_bridge_candidate"]
        self.assertEqual(len(salt), 1)
        self.assertAlmostEqual(salt.iloc[0].minimum_distance_A, 3.0)

    def test_bidirectional_hbond_screen_keeps_both_orientations(self):
        # Both serine hydroxyls can act as donor/acceptor in this distance-only
        # screen. The residue pair is one row and the shared atom pair is counted once.
        model = make_model(
            make_residue("SER", 1, [("OG", "O", [0, 0, 0]), ("N", "N", [20, 0, 0])]),
            make_residue("SER", 2, [("OG", "O", [3, 0, 0]), ("N", "N", [20, 3, 0])]),
        )
        result = analyze_chemical_interactions(model, ["H"], "A")
        hb = result[result.interaction_type == "hydrogen_bond_candidate"]
        self.assertEqual(len(hb), 1)
        self.assertEqual(hb.iloc[0].atom_pairs_within_cutoff, 1)
        self.assertIn("donor on antibody", hb.iloc[0].geometry_evidence)
        self.assertIn("donor on antigen", hb.iloc[0].geometry_evidence)

    def test_bidirectional_salt_bridge_detects_antigen_basic_group(self):
        model = make_model(
            make_residue("ASP", 1, [("OD1", "O", [0, 0, 0])]),
            make_residue("LYS", 2, [("NZ", "N", [3, 0, 0])]),
        )
        result = analyze_chemical_interactions(model, ["H"], "A")
        salt = result[result.interaction_type == "salt_bridge_candidate"]
        self.assertEqual(len(salt), 1)
        self.assertEqual(salt.iloc[0].atom_pairs_within_cutoff, 1)
        self.assertIn("basic group on antigen", salt.iloc[0].geometry_evidence)

    def test_hydrophobic_contact(self):
        model = make_model(
            make_residue("LEU", 1, [("CD1", "C", [0, 0, 0])]),
            make_residue("PHE", 2, [("CZ", "C", [4, 0, 0])]),
        )
        result = analyze_chemical_interactions(model, ["H"], "A")
        self.assertEqual(len(result[result.interaction_type == "hydrophobic_contact"]), 1)

    def test_hbond_is_labeled_distance_only_without_hydrogens(self):
        model = make_model(
            make_residue("LYS", 1, [("NZ", "N", [0, 0, 0])]),
            make_residue("ASP", 2, [("OD1", "O", [3, 0, 0])]),
        )
        result = analyze_chemical_interactions(model, ["H"], "A")
        hb = result[result.interaction_type == "hydrogen_bond_candidate"]
        self.assertEqual(len(hb), 1)
        self.assertIn("no hydrogen-angle validation", hb.iloc[0].geometry_evidence)


    def test_histidine_is_not_assumed_to_be_positively_charged(self):
        # Histidine protonation is context-dependent; distance alone is insufficient.
        model = make_model(
            make_residue("HIS", 1, [("ND1", "N", [0, 0, 0])]),
            make_residue("ASP", 2, [("OD1", "O", [3, 0, 0])]),
        )
        result = analyze_chemical_interactions(model, ["H"], "A")
        self.assertTrue(result[result.interaction_type == "salt_bridge_candidate"].empty)

    def test_histidine_sidechain_is_excluded_from_hbond_screen_without_tautomer_assignment(self):
        model = make_model(
            make_residue("HIS", 1, [("ND1", "N", [0, 0, 0])]),
            make_residue("ASP", 2, [("OD1", "O", [3, 0, 0])]),
        )
        result = analyze_chemical_interactions(model, ["H"], "A")
        self.assertTrue(
            result[result.interaction_type == "hydrogen_bond_candidate"].empty
        )

    def test_asparagine_donor_is_not_misclassified_as_salt_bridge(self):
        model = make_model(
            make_residue("ASN", 1, [("ND2", "N", [0, 0, 0])]),
            make_residue("ASP", 2, [("OD1", "O", [3, 0, 0])]),
        )
        result = analyze_chemical_interactions(model, ["H"], "A")
        self.assertTrue(result[result.interaction_type == "salt_bridge_candidate"].empty)

    def test_chemical_interactions_can_be_grouped_by_cdr(self):
        interactions = pd.DataFrame([{
            "interaction_type": "salt_bridge_candidate",
            "antibody_chain": "H", "antibody_residue": "ARG 50",
            "antigen_chain": "A", "antigen_residue": "ASP 10",
            "minimum_distance_A": 3.0, "atom_pairs_within_cutoff": 1,
            "geometry_evidence": "test",
        }])
        mapping = pd.DataFrame([{
            "antibody_chain": "H", "pdb_residue": "ARG 50",
            "imgt_position": "H50", "region": "CDR-H2",
        }])
        annotated = annotate_interactions_with_cdr(interactions, mapping)
        summary = summarize_chemical_interactions_by_region(annotated)
        self.assertEqual(summary.iloc[0].region, "CDR-H2")
        self.assertEqual(summary.iloc[0].residue_pair_interactions, 1)

    def test_summary_empty(self):
        result = summarize_chemical_interactions(pd.DataFrame())
        self.assertEqual(result["hydrophobic_contact"], 0)

    def test_rejects_missing_chain(self):
        model = make_model(
            make_residue("LYS", 1, [("NZ", "N", [0, 0, 0])]),
            make_residue("ASP", 2, [("OD1", "O", [3, 0, 0])]),
        )
        with self.assertRaises(ValueError):
            analyze_chemical_interactions(model, ["X"], "A")


if __name__ == "__main__":
    unittest.main()
