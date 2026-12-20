import csv
import json

from scripts.compare_arpeggio_benchmark import (
    compare_case, load_arpeggio, load_project_pairs, residue_identifier,
)


def test_load_project_pairs_reads_residue_pairs(tmp_path):
    path = tmp_path / "contacts.csv"
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=[
            "antibody_chain", "antibody_residue",
            "antigen_chain", "antigen_residue",
        ])
        writer.writeheader()
        writer.writerow({
            "antibody_chain": "H", "antibody_residue": "TYR 101",
            "antigen_chain": "A", "antigen_residue": "ASP 10",
        })
    assert load_project_pairs(path) == {("H", "TYR", 101, "", "A", "ASP", 10, "")}


def test_residue_identifier_preserves_insertion_code():
    assert residue_identifier("TYR 101A") == ("TYR", 101, "A")


def test_load_arpeggio_filters_nonprotein_wrong_chains_and_cutoff(tmp_path):
    path = tmp_path / "contacts.json"

    def atom(chain, residue, component="P", atom_name="CA"):
        return {
            "auth_asym_id": chain,
            "auth_seq_id": residue,
            "label_comp_type": component,
            "label_comp_id": "ALA",
            "auth_atom_id": atom_name,
        }

    records = [
        {"bgn": atom("H", 10), "end": atom("A", 20), "distance": 4.2,
         "contact": ["proximal"]},
        {"bgn": atom("A", 20), "end": atom("H", 10), "distance": 4.9,
         "contact": ["polar"]},
        {"bgn": atom("H", 11), "end": atom("A", 21, component="NON"), "distance": 2.0,
         "contact": ["proximal"]},
        {"bgn": atom("H", 12), "end": atom("A", 22), "distance": 5.1,
         "contact": ["proximal"]},
        {"bgn": atom("X", 13), "end": atom("A", 23), "distance": 2.0,
         "contact": ["proximal"]},
    ]
    path.write_text(json.dumps(records))

    pairs, atom_pairs, categories, details = load_arpeggio(path, {"H"}, "A", 5.0)
    assert pairs == {("H", "ALA", 10, "", "A", "ALA", 20, "")}
    assert len(atom_pairs) == 1
    assert categories == {"proximal": 1, "polar": 1}
    assert details["antibody_residues"] == 1
    assert details["antigen_residues"] == 1


def test_compare_case_reports_exact_match_and_mismatches(tmp_path):
    project = tmp_path / "project.csv"
    with project.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=[
            "antibody_chain", "antibody_residue",
            "antigen_chain", "antigen_residue",
        ])
        writer.writeheader()
        writer.writerow({
            "antibody_chain": "H", "antibody_residue": "TYR 101",
            "antigen_chain": "A", "antigen_residue": "ASP 10",
        })

    arpeggio = tmp_path / "arpeggio.json"

    def atom(chain, residue, comp, name, insertion=" "):
        return {
            "auth_asym_id": chain, "auth_seq_id": residue,
            "pdbx_PDB_ins_code": insertion, "label_comp_type": "P",
            "label_comp_id": comp, "auth_atom_id": name,
        }

    arpeggio.write_text(json.dumps([{
        "bgn": atom("H", 101, "TYR", "CZ"),
        "end": atom("A", 10, "ASP", "OD1"),
        "distance": 3.2,
        "contact": ["polar"],
    }]))

    result = compare_case("TEST", project, arpeggio, {"H"}, "A", 5.0)
    assert result["residue_pair_sets_identical"] is True
    assert result["project_residue_pairs"] == 1
    assert result["arpeggio_residue_pairs"] == 1
    assert result["arpeggio_unique_atom_pairs"] == 1
    assert result["project_only_residue_pairs"] == []
    assert result["arpeggio_only_residue_pairs"] == []


def test_compare_case_detects_insertion_code_mismatch(tmp_path):
    project = tmp_path / "project.csv"
    project.write_text(
        "antibody_chain,antibody_residue,antigen_chain,antigen_residue\n"
        "H,TYR 101A,A,ASP 10\n"
    )
    arpeggio = tmp_path / "arpeggio.json"
    atom = lambda chain, residue, comp, name, ins: {
        "auth_asym_id": chain, "auth_seq_id": residue,
        "pdbx_PDB_ins_code": ins, "label_comp_type": "P",
        "label_comp_id": comp, "auth_atom_id": name,
    }
    arpeggio.write_text(json.dumps([{
        "bgn": atom("H", 101, "TYR", "CZ", " "),
        "end": atom("A", 10, "ASP", "OD1", " "),
        "distance": 3.2, "contact": ["polar"],
    }]))
    result = compare_case("TEST", project, arpeggio, {"H"}, "A", 5.0)
    assert result["residue_pair_sets_identical"] is False
    assert len(result["project_only_residue_pairs"]) == 1
    assert len(result["arpeggio_only_residue_pairs"]) == 1
