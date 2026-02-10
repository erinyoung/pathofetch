import os
import tarfile
import pytest
from unittest.mock import patch, MagicMock
from pathofetch import cli

# -----------------------------
# 1. Test invalid cluster handling (Mocked)
# -----------------------------
@patch("pathofetch.cli.get_ftp_connection")
def test_fetch_returns_false_for_invalid_cluster(mock_ftp_conn, tmp_path):
    """Fetching a non-existent cluster returns False without hitting the network"""
    # Create a mock FTP object
    mock_ftp = MagicMock()
    # Mock nlst to return an empty list (organism not found)
    mock_ftp.nlst.return_value = []
    mock_ftp_conn.return_value = mock_ftp

    result = cli.fetch_snp_matrix(
        organism="FakeOrganism",
        cluster_id="INVALID123",
        out_file=tmp_path / "matrix.csv",
        qc_file_arg="AUTO"
    )
    assert result is False
    mock_ftp.quit.assert_called_once()

# -----------------------------
# 2. Test processing a minimal tarball
# -----------------------------
def test_process_tarball_creates_matrix_and_qc(tmp_path):
    """Test that a minimal tarball generates a matrix and stats"""
    tar_path = tmp_path / "test_cluster.tar.gz"
    matrix_path = tmp_path / "matrix.csv"

    # Mimic real dnapars file
    dnapars_content = "header\nseq1 ATCGTA\nseq2 ATGGTA\nseq3 ATCGTT\n"
    dnapars_file = tmp_path / "dnapars.txt"
    dnapars_file.write_text(dnapars_content)

    with tarfile.open(tar_path, "w:gz") as tar:
        tar.add(dnapars_file, arcname="dnapars.txt")

    # Use a patch to avoid the "filter" DeprecationWarning in Python 3.12+
    # if your cli.py doesn't have it set.
    stats = cli.process_tarball(str(tar_path), str(matrix_path))

    assert os.path.exists(matrix_path)
    assert stats["num_sample"] == 3
    assert stats["snp_alignment_length"] == 6
    assert float(stats["avg_pairwise_distance"]) > 0

# -----------------------------
# 3. Test writing QC file
# -----------------------------
def test_write_qc_file(tmp_path):
    """Test that QC CSV file is written correctly"""
    qc_data = {"num_sample": 3, "avg_pairwise_distance": 1.33}
    qc_file = tmp_path / "qc.csv"
    cli.write_qc_file(qc_file, qc_data)

    content = qc_file.read_text()
    assert "num_sample,3" in content
    assert "avg_pairwise_distance,1.33" in content
    