from unittest.mock import MagicMock

from pathofetch import ftp


def test_normalize_organism_name():
    assert ftp.normalize_organism_name("  Klebsiella pneumoniae ") == "Klebsiella_pneumoniae"
    assert ftp.normalize_organism_name("Klebsiella") == "Klebsiella"


def test_get_snp_trees_dir_with_and_without_pdg():
    assert (
        ftp.get_snp_trees_dir("Klebsiella", pdg_id="PDG000000012.2605")
        == "/pathogen/Results/Klebsiella/PDG000000012.2605/SNP_trees"
    )
    assert (
        ftp.get_snp_trees_dir("Klebsiella pneumoniae", pdg_id="NA")
        == "/pathogen/Results/Klebsiella_pneumoniae/latest_snps/SNP_trees"
    )
    assert (
        ftp.get_snp_trees_dir("Salmonella")
        == "/pathogen/Results/Salmonella/latest_snps/SNP_trees"
    )


def test_validate_organism_success_and_failure():
    mock_ftp = MagicMock()
    mock_ftp.nlst.return_value = [
        "BioProject_Hierarchy",
        "README.txt",
        "Klebsiella",
        "Salmonella",
    ]

    assert ftp.validate_organism(mock_ftp, "Klebsiella") is True
    assert ftp.validate_organism(mock_ftp, "Unknown_org") is False


def test_validate_snp_cluster_finds_archive():
    mock_ftp = MagicMock()
    listing = [
        "drwxr-xr-x 2 ftp ftp 4096 Oct 25 05:18 .",
        "-rw-r--r-- 1 ftp ftp 4192 Oct 25 05:18 PDS000005542.1.tar.gz",
        "-rw-r--r-- 1 ftp ftp 98304 Oct 25 05:17 PDS000005543.12.tar.gz",
    ]

    def fake_retrlines(cmd, callback):
        assert cmd == "LIST"
        for line in listing:
            callback(line)

    mock_ftp.retrlines.side_effect = fake_retrlines

    found, fname, fdate, fsize = ftp.validate_snp_cluster(
        mock_ftp, "Klebsiella", "PDS000005542.1", pdg_id="PDG000000012.2605"
    )
    assert found is True
    assert fname == "PDS000005542.1.tar.gz"
    assert fdate == "Oct 25 05:18"
    assert fsize == 4192
    mock_ftp.cwd.assert_called_with("/pathogen/Results/Klebsiella/PDG000000012.2605/SNP_trees")


def test_download_cluster_tarball_writes_file(tmp_path):
    mock_ftp = MagicMock()
    payload = b"fake-tarball-bytes"

    def fake_retrbinary(cmd, callback):
        assert cmd == "RETR PDS000005542.1.tar.gz"
        callback(payload)

    mock_ftp.retrbinary.side_effect = fake_retrbinary
    out_tar = tmp_path / "nested" / "PDS000005542.1.tar.gz"

    ok = ftp.download_cluster_tarball(
        ftp=mock_ftp,
        organism="Klebsiella",
        filename="PDS000005542.1.tar.gz",
        file_size=len(payload),
        local_tar_path=str(out_tar),
        pdg_id="PDG000000012.2605",
    )

    assert ok is True
    assert out_tar.read_bytes() == payload