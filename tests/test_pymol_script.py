import tempfile
import unittest
from pathlib import Path

import pandas as pd

from scripts.generate_pymol_script import build_pymol_script, pymol_resi, selection


class PyMOLScriptTests(unittest.TestCase):
    def test_pymol_residue_label_supports_insertion_code(self):
        self.assertEqual(pymol_resi("ASP 28A"), "28A")
        self.assertEqual(pymol_resi("GLY -2"), "-2")

    def test_invalid_residue_label_is_rejected(self):
        with self.assertRaises(ValueError):
            pymol_resi("not a residue")

    def test_selection_deduplicates_residues(self):
        self.assertEqual(selection("A", ["ASP 28", "GLY 30", "ASP 28"]),
                         "chain A and resi 28+30")

    def test_build_script_supports_non_default_chain_ids(self):
        with tempfile.TemporaryDirectory() as directory:
            mapping_path = Path(directory) / "mapping.csv"
            contacts_path = Path(directory) / "contacts.csv"
            pd.DataFrame([
                {"antibody_chain": "B", "pdb_residue": "TYR 49", "region": "Framework", "chain_type": "K"},
                {"antibody_chain": "C", "pdb_residue": "GLY 103", "region": "CDR-H3", "chain_type": "H"},
                {"antibody_chain": "B", "pdb_residue": "THR 94", "region": "CDR-L3", "chain_type": "K"},
            ]).to_csv(mapping_path, index=False)
            pd.DataFrame([
                {"antibody_chain": "C", "antibody_residue": "GLY 103",
                 "antigen_chain": "A", "antigen_residue": "LYS 593"},
                {"antibody_chain": "B", "antibody_residue": "THR 94",
                 "antigen_chain": "A", "antigen_residue": "ASP 560"},
            ]).to_csv(contacts_path, index=False)

            script = build_pymol_script("3WD5.pdb", str(mapping_path),
                                        str(contacts_path), "results/3WD5",
                                        antigen_chain="A")
            self.assertIn("color gray70, chain A", script)
            self.assertIn("color lightblue, chain B", script)
            self.assertIn("color slate, chain C", script)
            self.assertIn("select cdr_h3_c, chain C and resi 103", script)
            self.assertIn("select interface_antigen_a, chain A and resi 560+593", script)
            self.assertIn("orient complex", script)
            self.assertIn("zoom interface_all", script)
            self.assertIn("show sticks, interface_all", script)
            self.assertIn("set cartoon_transparency, 0.60, complex", script)
            self.assertIn("set stick_radius, 0.14", script)
            self.assertIn("zoom interface_all, 8", script)
            self.assertIn("cmd.png('results/3WD5_overview.png', 2200, 1600, 300, 1)", script)
            self.assertIn("cmd.png('results/3WD5_interface_detail.png', 2200, 1600, 300, 1)", script)
            self.assertIn("cmd.save('results/3WD5_interface.pse')", script)

    def test_antigen_chain_mismatch_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            mapping_path = Path(directory) / "mapping.csv"
            contacts_path = Path(directory) / "contacts.csv"
            pd.DataFrame([
                {"antibody_chain": "B", "pdb_residue": "TYR 49", "region": "Framework", "chain_type": "K"},
                {"antibody_chain": "C", "pdb_residue": "GLY 103", "region": "CDR-H3", "chain_type": "H"},
            ]).to_csv(mapping_path, index=False)
            pd.DataFrame([
                {"antibody_chain": "C", "antibody_residue": "GLY 103",
                 "antigen_chain": "A", "antigen_residue": "LYS 593"},
            ]).to_csv(contacts_path, index=False)
            with self.assertRaises(ValueError):
                build_pymol_script("3WD5.pdb", str(mapping_path),
                                   str(contacts_path), antigen_chain="C")


if __name__ == "__main__":
    unittest.main()
