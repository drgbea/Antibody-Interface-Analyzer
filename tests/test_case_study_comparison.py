import pandas as pd

from scripts.compare_case_studies import summarize_residue_contributions


def test_residue_contribution_summary_counts_unique_antigen_partners():
    contacts = pd.DataFrame([
        {
            "antibody_chain": "H",
            "antibody_residue": "TYR 50",
            "antigen_residue": "ASP 10",
            "minimum_distance_A": 3.0,
            "atom_pairs_within_cutoff": 4,
            "imgt_position": "H50",
            "region": "CDR-H2",
        },
        {
            "antibody_chain": "H",
            "antibody_residue": "TYR 50",
            "antigen_residue": "GLU 11",
            "minimum_distance_A": 3.5,
            "atom_pairs_within_cutoff": 2,
            "imgt_position": "H50",
            "region": "CDR-H2",
        },
        {
            "antibody_chain": "H",
            "antibody_residue": "TYR 50",
            "antigen_residue": "ASP 10",
            "minimum_distance_A": 2.8,
            "atom_pairs_within_cutoff": 3,
            "imgt_position": "H50",
            "region": "CDR-H2",
        },
    ])

    summary = summarize_residue_contributions(contacts)
    row = summary.iloc[0]

    assert row["unique_antigen_partners"] == 2
    assert row["residue_pair_contacts"] == 3
    assert row["atom_pairs_within_cutoff"] == 9
    assert row["minimum_distance_A"] == 2.8


def test_residue_contribution_summary_merges_chemical_candidates():
    contacts = pd.DataFrame([{
        "antibody_chain": "L",
        "antibody_residue": "ARG 30",
        "antigen_residue": "GLU 20",
        "minimum_distance_A": 3.1,
        "atom_pairs_within_cutoff": 5,
        "imgt_position": "L36",
        "region": "CDR-L1",
    }])
    chemical = pd.DataFrame([
        {"antibody_chain": "L", "antibody_residue": "ARG 30",
         "interaction_type": "hydrogen_bond_candidate"},
        {"antibody_chain": "L", "antibody_residue": "ARG 30",
         "interaction_type": "salt_bridge_candidate"},
    ])

    summary = summarize_residue_contributions(contacts, chemical)
    row = summary.iloc[0]

    assert row["hydrogen_bond_candidate_count"] == 1
    assert row["salt_bridge_candidate_count"] == 1
    assert row["hydrophobic_contact_count"] == 0


def test_residue_contribution_summary_rejects_incomplete_contacts():
    contacts = pd.DataFrame([{"antibody_chain": "H"}])

    try:
        summarize_residue_contributions(contacts)
    except ValueError as exc:
        assert "missing columns" in str(exc)
    else:
        raise AssertionError("Expected incomplete contact data to be rejected")
