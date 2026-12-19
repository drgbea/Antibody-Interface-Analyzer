import unittest
import numpy as np
from Bio.PDB import Structure, Model, Chain, Residue, Atom
from src.contacts import analyze_interface, summarize_interface


def make_residue(name, number, xyz):
    residue = Residue.Residue((" ", number, " "), name, " ")
    atom = Atom.Atom("CA", np.array(xyz, dtype=float), 0.0, 1.0, " ", " CA ", number, element="C")
    residue.add(atom)
    return residue


class ContactTests(unittest.TestCase):
    def setUp(self):
        structure = Structure.Structure("test")
        model = Model.Model(0)
        structure.add(model)
        antibody, antigen = Chain.Chain("A"), Chain.Chain("C")
        antibody.add(make_residue("ALA", 1, [0, 0, 0]))
        antigen.add(make_residue("GLY", 2, [4, 0, 0]))
        model.add(antibody)
        model.add(antigen)
        self.model = model

    def test_contact_within_cutoff(self):
        df = analyze_interface(self.model, ["A"], "C", 5.0)
        self.assertEqual(len(df), 1)
        self.assertEqual(df.iloc[0]["atom_pairs_within_cutoff"], 1)
        self.assertAlmostEqual(df.iloc[0]["minimum_distance_A"], 4.0)

    def test_contacts_are_monotonic_with_increasing_cutoff(self):
        at_4 = analyze_interface(self.model, ["A"], "C", 4.0)
        at_5 = analyze_interface(self.model, ["A"], "C", 5.0)
        at_6 = analyze_interface(self.model, ["A"], "C", 6.0)
        self.assertLessEqual(len(at_4), len(at_5))
        self.assertLessEqual(len(at_5), len(at_6))

    def test_cutoff_boundary_is_inclusive(self):
        # The implementation defines a contact as distance <= cutoff.
        self.assertEqual(len(analyze_interface(self.model, ["A"], "C", 4.0)), 1)
        self.assertTrue(analyze_interface(self.model, ["A"], "C", 3.999).empty)

    def test_no_contact_outside_cutoff(self):
        self.assertTrue(analyze_interface(self.model, ["A"], "C", 3.0).empty)

    def test_summary(self):
        result = summarize_interface(analyze_interface(self.model, ["A"], "C", 5.0))
        self.assertEqual(result["residue_pair_count"], 1)
        self.assertEqual(result["antibody_residue_count"], 1)
        self.assertEqual(result["antigen_residue_count"], 1)

    def test_same_chain_rejected(self):
        with self.assertRaises(ValueError):
            analyze_interface(self.model, ["A"], "A", 5.0)

    def test_missing_chain_rejected(self):
        with self.assertRaises(ValueError):
            analyze_interface(self.model, ["B"], "C", 5.0)

    def test_duplicate_antibody_chain_rejected(self):
        with self.assertRaises(ValueError):
            analyze_interface(self.model, ["A", "A"], "C", 5.0)


if __name__ == "__main__":
    unittest.main()
