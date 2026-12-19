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
        self.assertEqual(
            selection("A", ["ASP 28", "GLY 30", "ASP 28"]),
            "chain A and resi 28+30",
        )

    def test_build_script_contains_cdr_and_interface_selections(self):
        with tempfile.TemporaryDirectory() as directory:
            mapping_path = Path(directory) / "mapping.csv"
            contacts_path = Path(directory) / "contacts.csv"
            pd.DataFrame([
                {"antibody_chain": "A", "pdb_residue": "TYR 49", "region": "Framework"},
                {"antibody_chain": "B", "pdb_residue": "GLY 103", "region": "CDR-H3"},
                {"antibody_chain": "A", "pdb_residue": "THR 94", "region": "CDR-L3"},
            ]).to_csv(mapping_path, index=False)
            pd.DataFrame([
                {"antibody_chain": "B", "antibody_residue": "GLY 103",
                 "antigen_chain": "C", "antigen_residue": "LYS 593"},
                {"antibody_chain": "A", "antibody_residue": "THR 94",
                 "antigen_chain": "C", "antigen_residue": "ASP 560"},
            ]).to_csv(contacts_path, index=False)

            script = build_pymol_script(
                "1N8Z.pdb", str(mapping_path), str(contacts_path)
            )
            self.assertIn("select cdr_h3_b, chain B and resi 103", script)
            self.assertIn("select cdr_l3_a, chain A and resi 94", script)
            self.assertIn("select interface_antigen_c, chain C and resi 560+593", script)
            self.assertIn("save results/1N8Z_interface.pse", script)


if __name__ == "__main__":
    unittest.main()
