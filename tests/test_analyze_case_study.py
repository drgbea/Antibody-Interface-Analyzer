import sys
from unittest.mock import patch

import pytest

from scripts.analyze_case_study import main


def test_case_study_cli_rejects_pdb_without_coordinate_models(tmp_path, capsys):
    pdb_path = tmp_path / "no_coordinates.pdb"
    pdb_path.write_text("HEADER    TEST STRUCTURE\nEND\n")

    with patch.object(
        sys,
        "argv",
        ["analyze_case_study.py", "--pdb", str(pdb_path)],
    ):
        with pytest.raises(SystemExit) as exc_info:
            main()

    assert exc_info.value.code == 2
    assert "does not contain a coordinate model" in capsys.readouterr().err
