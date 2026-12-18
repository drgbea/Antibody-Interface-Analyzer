import unittest
import numpy as np
from Bio.PDB import Structure, Model, Chain, Residue, Atom
from src.structure import chain_ids, chain_sequence, residue_label, protein_residues


class StructureUtilityTests(unittest.TestCase):
    def test_chain_ids(self):
        structure = Structure.Structure("test")
        model = Model.Model(0)
        structure.add(model)
        model.add(Chain.Chain("A"))
        model.add(Chain.Chain("B"))
        self.assertEqual(chain_ids(structure), ["A", "B"])

    def test_residue_label_insertion_code(self):
        residue = Residue.Residue((" ", 42, "A"), "GLY", " ")
        self.assertEqual(residue_label(residue), "GLY 42A")

    def test_chain_sequence(self):
        structure = Structure.Structure("test")
        model, chain = Model.Model(0), Chain.Chain("A")
        structure.add(model)
        model.add(chain)
        residue = Residue.Residue((" ", 1, " "), "ALA", " ")
        residue.add(Atom.Atom("CA", np.array([0., 0., 0.]), 0, 1, " ", " CA ", 1, element="C"))
        chain.add(residue)
        self.assertEqual(chain_sequence(chain), "A")

    def test_hetero_residues_excluded(self):
        chain = Chain.Chain("A")
        hetero = Residue.Residue(("H_NAG", 1, " "), "NAG", " ")
        chain.add(hetero)
        self.assertEqual(list(protein_residues(chain)), [])


if __name__ == "__main__":
    unittest.main()
