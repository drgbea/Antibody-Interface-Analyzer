import unittest

import pandas as pd

from src.contributions import summarize_residue_contributions


class ResidueContributionTests(unittest.TestCase):
    def setUp(self):
        self.contacts = pd.DataFrame([
            {
                "antibody_chain": "H",
                "antibody_residue": "TYR 50",
                "antigen_residue": "ASP 10",
                "minimum_distance_A": 3.1,
                "atom_pairs_within_cutoff": 4,
                "imgt_position": "H50",
                "region": "CDR-H2",
            },
            {
                "antibody_chain": "H",
                "antibody_residue": "TYR 50",
                "antigen_residue": "GLU 11",
                "minimum_distance_A": 3.8,
                "atom_pairs_within_cutoff": 2,
                "imgt_position": "H50",
                "region": "CDR-H2",
            },
            {
                "antibody_chain": "L",
                "antibody_residue": "ARG 30",
                "antigen_residue": "ASP 10",
                "minimum_distance_A": 4.2,
                "atom_pairs_within_cutoff": 1,
                "imgt_position": "L30",
                "region": "CDR-L1",
            },
        ])

    def test_aggregates_geometric_contributions_per_antibody_residue(self):
        result = summarize_residue_contributions(self.contacts)
        heavy = result[result.antibody_chain == "H"].iloc[0]

        self.assertEqual(heavy.unique_antigen_partners, 2)
        self.assertEqual(heavy.residue_pair_contacts, 2)
        self.assertEqual(heavy.atom_pairs_within_cutoff, 6)
        self.assertAlmostEqual(heavy.minimum_distance_A, 3.1)

    def test_adds_chemical_candidate_counts_to_matching_residue(self):
        chemical = pd.DataFrame([
            {
                "antibody_chain": "H",
                "antibody_residue": "TYR 50",
                "interaction_type": "hydrogen_bond_candidate",
            },
            {
                "antibody_chain": "H",
                "antibody_residue": "TYR 50",
                "interaction_type": "hydrogen_bond_candidate",
            },
            {
                "antibody_chain": "L",
                "antibody_residue": "ARG 30",
                "interaction_type": "salt_bridge_candidate",
            },
        ])

        result = summarize_residue_contributions(self.contacts, chemical)
        heavy = result[result.antibody_chain == "H"].iloc[0]
        light = result[result.antibody_chain == "L"].iloc[0]

        self.assertEqual(heavy.hydrogen_bond_candidate_count, 2)
        self.assertEqual(heavy.salt_bridge_candidate_count, 0)
        self.assertEqual(light.salt_bridge_candidate_count, 1)
        self.assertEqual(light.hydrophobic_contact_count, 0)

    def test_does_not_merge_same_residue_label_across_chains(self):
        contacts = pd.concat([
            self.contacts,
            pd.DataFrame([{
                "antibody_chain": "L",
                "antibody_residue": "TYR 50",
                "antigen_residue": "ASN 12",
                "minimum_distance_A": 4.0,
                "atom_pairs_within_cutoff": 3,
                "imgt_position": "L50",
                "region": "CDR-L2",
            }]),
        ], ignore_index=True)

        result = summarize_residue_contributions(contacts)
        same_label = result[result.antibody_residue == "TYR 50"]

        self.assertEqual(len(same_label), 2)
        self.assertEqual(set(same_label.antibody_chain), {"H", "L"})
        light_row = same_label[same_label.antibody_chain == "L"].iloc[0]
        self.assertEqual(light_row.unique_antigen_partners, 1)

    def test_rejects_contacts_missing_required_columns(self):
        with self.assertRaisesRegex(ValueError, "missing"):
            summarize_residue_contributions(pd.DataFrame({"antibody_chain": ["H"]}))

    def test_rejects_chemical_table_missing_required_columns(self):
        chemical = pd.DataFrame([{"antibody_chain": "H"}])
        with self.assertRaisesRegex(ValueError, "Chemical interactions table"):
            summarize_residue_contributions(self.contacts, chemical)


if __name__ == "__main__":
    unittest.main()
