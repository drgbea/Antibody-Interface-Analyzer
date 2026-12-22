import unittest

from src.input_validation import (
    MAX_PDB_SIZE_BYTES,
    safe_filename_stem,
    validate_chain_ids,
    validate_pdb_id,
    validate_pdb_size,
)


class InputValidationTests(unittest.TestCase):
    def test_valid_pdb_id_is_normalized(self):
        self.assertEqual(validate_pdb_id("1n8z"), "1N8Z")

    def test_invalid_pdb_ids_are_rejected(self):
        for value in ("../x", "1N8", "1N8Z.pdb", "ABCD", "1N8Z/../../x", ""):
            with self.subTest(value=value), self.assertRaises(ValueError):
                validate_pdb_id(value)

    def test_valid_chain_ids(self):
        validate_chain_ids(["A", "B"], "C")

    def test_duplicate_chain_ids_are_rejected(self):
        with self.assertRaises(ValueError):
            validate_chain_ids(["A", "A"], "C")

    def test_invalid_chain_ids_are_rejected(self):
        for chains, antigen in ((["AA", "B"], "C"), (["A", " "], "C"), (["A", "B"], "../")):
            with self.subTest(chains=chains, antigen=antigen), self.assertRaises(ValueError):
                validate_chain_ids(chains, antigen)

    def test_pdb_size_boundaries(self):
        validate_pdb_size(1)
        validate_pdb_size(MAX_PDB_SIZE_BYTES)
        with self.assertRaises(ValueError):
            validate_pdb_size(0)
        with self.assertRaises(ValueError):
            validate_pdb_size(MAX_PDB_SIZE_BYTES + 1)

    def test_uploaded_filename_is_sanitized(self):
        self.assertEqual(safe_filename_stem("../../my structure.pdb"), "my_structure")
        self.assertEqual(safe_filename_stem("../../../.pdb"), "uploaded_structure")


if __name__ == "__main__":
    unittest.main()
