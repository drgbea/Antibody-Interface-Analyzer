import unittest
import pandas as pd

from src.numbering import (
    _align_numbered_sequence_to_structure,
    annotate_contacts_with_cdr,
    summarize_cdr_contribution,
)


class NumberingMappingTests(unittest.TestCase):
    def test_maps_variable_domain_inside_full_chain(self):
        self.assertEqual(
            _align_numbered_sequence_to_structure("ACDEFG", "MNPACDEFGQQ"),
            {0: 3, 1: 4, 2: 5, 3: 6, 4: 7, 5: 8},
        )

    def test_maps_across_unresolved_coordinate_gap(self):
        self.assertEqual(
            _align_numbered_sequence_to_structure("ACDEFGHIKL", "ACDEFHIKL"),
            {0: 0, 1: 1, 2: 2, 3: 3, 4: 4, 6: 5, 7: 6, 8: 7, 9: 8},
        )

    def test_rejects_low_coverage(self):
        with self.assertRaises(ValueError):
            _align_numbered_sequence_to_structure("ACDEFGHIK", "ACD")

    def test_rejects_ambiguous_repeated_sequence_mapping(self):
        # The three-residue query can map equally well to either copy.
        with self.assertRaisesRegex(ValueError, "Ambiguous sequence-to-structure mapping"):
            _align_numbered_sequence_to_structure("AAA", "AAAA")

    def test_annotates_contact_rows(self):
        contacts = pd.DataFrame([{
            "antibody_chain": "A", "antibody_residue": "TYR 30",
            "antigen_chain": "C", "antigen_residue": "GLU 100",
            "minimum_distance_A": 3.2, "atom_pairs_within_cutoff": 4,
        }])
        mapping = pd.DataFrame([{
            "antibody_chain": "A", "pdb_residue": "TYR 30",
            "imgt_position": "L30", "region": "CDR-L1",
        }])
        result = annotate_contacts_with_cdr(contacts, mapping)
        self.assertEqual(result.iloc[0]["region"], "CDR-L1")
        self.assertEqual(result.iloc[0]["imgt_position"], "L30")

    def test_summary_counts_unique_residues_and_pairs(self):
        data = pd.DataFrame([
            {"antibody_chain": "L", "antibody_residue": "TYR 30", "region": "CDR-L1"},
            {"antibody_chain": "L", "antibody_residue": "TYR 30", "region": "CDR-L1"},
            {"antibody_chain": "L", "antibody_residue": "SER 31", "region": "CDR-L1"},
            {"antibody_chain": "H", "antibody_residue": "TYR 30", "region": "CDR-L1"},
            {"antibody_chain": "H", "antibody_residue": "ARG 50", "region": "Framework"},
        ])
        result = summarize_cdr_contribution(data).set_index("region")
        self.assertEqual(result.loc["CDR-L1", "unique_antibody_residues"], 3)
        self.assertEqual(result.loc["CDR-L1", "residue_pair_contacts"], 4)
        self.assertEqual(result.loc["Framework", "unique_antibody_residues"], 1)


if __name__ == "__main__":
    unittest.main()
