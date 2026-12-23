import sys
from unittest.mock import patch

import pytest

from pathofetch import cli


def test_cli_passes_pdg_and_newick_file(monkeypatch):
    captured = {}

    def fake_fetch(**kwargs):
        captured.update(kwargs)
        return True

    monkeypatch.setattr(cli, "fetch_snp_matrix", fake_fetch)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "pathofetch",
            "-o",
            "Klebsiella",
            "-c",
            "PDS000127273.60",
            "--pdg",
            "PDG000000012.2605",
            "-n",
            "out/tree.newick",
            "-f",
            "out/matrix.csv",
            "-q",
        ],
    )

    cli.main()

    assert captured == {
        "organism": "Klebsiella",
        "cluster_id": "PDS000127273.60",
        "out_file": "out/matrix.csv",
        "tar_file": None,
        "qc_file_arg": "AUTO",
        "pdg_id": "PDG000000012.2605",
        "newick_file": "out/tree.newick",
    }


def test_cli_missing_required_args_exits(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["pathofetch", "-o", "Klebsiella"])
    with pytest.raises(SystemExit) as exc:
        cli.main()
    assert exc.value.code == 1
