import pytest

from src.input_validation import MAX_PDB_ATOMS, MAX_PDB_BYTES, MAX_PDB_RESIDUES, normalize_pdb_id, validate_model_complexity, validate_pdb_size


class FakeModel:
    def __init__(self, atoms, residues):
        self.atoms = atoms
        self.residues = residues

    def get_atoms(self):
        return iter(range(self.atoms))

    def get_residues(self):
        return iter(range(self.residues))


@pytest.mark.parametrize(("value", "expected"), [("1n8z", "1N8Z"), (" 3wd5 ", "3WD5"), ("A0B1", "A0B1")])
def test_normalize_pdb_id_accepts_four_alphanumeric_characters(value, expected):
    assert normalize_pdb_id(value) == expected


@pytest.mark.parametrize("value", ["", "1NZ", "1N8ZZ", "../1N8", "1N_"])
def test_normalize_pdb_id_rejects_invalid_values(value):
    with pytest.raises(ValueError, match="exactly four"):
        normalize_pdb_id(value)


def test_validate_pdb_size_accepts_limit_and_rejects_larger_input():
    validate_pdb_size(b"x" * MAX_PDB_BYTES)
    with pytest.raises(ValueError, match="25 MB"):
        validate_pdb_size(b"x" * (MAX_PDB_BYTES + 1))


def test_validate_model_complexity_accepts_model_within_limits():
    validate_model_complexity(FakeModel(MAX_PDB_ATOMS, MAX_PDB_RESIDUES))


def test_validate_model_complexity_rejects_excessive_atom_count():
    with pytest.raises(ValueError, match="atoms"):
        validate_model_complexity(FakeModel(MAX_PDB_ATOMS + 1, 1))


def test_validate_model_complexity_rejects_excessive_residue_count():
    with pytest.raises(ValueError, match="residues"):
        validate_model_complexity(FakeModel(1, MAX_PDB_RESIDUES + 1))
