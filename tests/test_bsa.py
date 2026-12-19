import unittest
import numpy as np
from Bio.PDB import Structure, Model, Chain, Residue, Atom
from src.bsa import calculate_buried_surface_area


def make_residue(name, number, xyz):
    residue = Residue.Residue((" ", number, " "), name, " ")
    atom = Atom.Atom(
        "CA", np.array(xyz, dtype=float), 0.0, 1.0, " ",
        " CA ", number, element="C"
    )
    residue.add(atom)
    return residue


def make_model(distance=4.0):
    structure = Structure.Structure("test")
    model = Model.Model(0)
    structure.add(model)
    antibody, antigen = Chain.Chain("A"), Chain.Chain("C")
    antibody.add(make_residue("ALA", 1, [0, 0, 0]))
    antigen.add(make_residue("GLY", 2, [distance, 0, 0]))
    model.add(antibody)
    model.add(antigen)
    return model


class BSATests(unittest.TestCase):
    def test_overlap_produces_positive_buried_area(self):
        result = calculate_buried_surface_area(make_model(4.0), ["A"], "C", n_points=500)
        self.assertGreater(result["total_buried_area_A2"], 0)
        self.assertAlmostEqual(
            result["interface_bsa_A2"],
            result["total_buried_area_A2"] / 2.0
        )

    def test_distant_partners_have_near_zero_buried_area(self):
        result = calculate_buried_surface_area(make_model(20.0), ["A"], "C", n_points=500)
        self.assertAlmostEqual(result["total_buried_area_A2"], 0.0, delta=0.1)

    def test_input_model_is_not_modified(self):
        model = make_model(4.0)
        calculate_buried_surface_area(model, ["A"], "C", n_points=100)
        self.assertFalse(hasattr(model["A"][(" ", 1, " ")], "sasa"))

    def test_non_protein_residue_does_not_occlude_sasa(self):
        baseline = calculate_buried_surface_area(
            make_model(4.0), ["A"], "C", n_points=300
        )
        model_with_unknown = make_model(4.0)
        unknown = Residue.Residue((" ", 3, " "), "UNK", " ")
        unknown.add(Atom.Atom(
            "CA", np.array([2.0, 0.0, 0.0]), 0.0, 1.0, " ",
            " CA ", 3, element="C"
        ))
        model_with_unknown["A"].add(unknown)
        observed = calculate_buried_surface_area(
            model_with_unknown, ["A"], "C", n_points=300
        )
        self.assertAlmostEqual(
            observed["interface_bsa_A2"], baseline["interface_bsa_A2"], places=8
        )

    def test_missing_chain_rejected(self):
        with self.assertRaises(ValueError):
            calculate_buried_surface_area(make_model(), ["B"], "C")

    def test_same_chain_rejected(self):
        with self.assertRaises(ValueError):
            calculate_buried_surface_area(make_model(), ["A"], "A")

    def test_invalid_parameters_rejected(self):
        with self.assertRaises(ValueError):
            calculate_buried_surface_area(make_model(), ["A"], "C", probe_radius=0)
        with self.assertRaises(ValueError):
            calculate_buried_surface_area(make_model(), ["A"], "C", n_points=10)


if __name__ == "__main__":
    unittest.main()
