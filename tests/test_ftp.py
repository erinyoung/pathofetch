import io
from unittest.mock import patch

from pathofetch import ftp


class _FakeResponse:
    """Minimal context-managed byte stream standing in for urllib responses."""

    def __init__(self, data: bytes, headers: dict | None = None):
        self._buf = io.BytesIO(data)
        self.headers = headers or {}

    def read(self, size: int = -1) -> bytes:
        return self._buf.read(size)

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self._buf.close()


def test_normalize_organism_name():
    assert (
        ftp.normalize_organism_name("  Klebsiella pneumoniae ")
        == "Klebsiella_pneumoniae"
    )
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
    html = b"""
    <html><body>
      <a href="BioProject_Hierarchy/">BioProject_Hierarchy/</a>
      <a href="README.txt">README.txt</a>
      <a href="Klebsiella/">Klebsiella/</a>
      <a href="Salmonella/">Salmonella/</a>
    </body></html>
    """

    with patch("urllib.request.urlopen", return_value=_FakeResponse(html)):
        assert ftp.validate_organism(None, "Klebsiella") is True

    with patch("urllib.request.urlopen", return_value=_FakeResponse(html)):
        assert ftp.validate_organism(None, "Unknown_org") is False


def test_validate_snp_cluster_finds_archive():
    html = b"""
    <html><body>
      <a href="PDS000005542.1.tar.gz">PDS000005542.1.tar.gz</a>  25-Oct-2026 05:18  4192
      <a href="PDS000005543.12.tar.gz">PDS000005543.12.tar.gz</a>  25-Oct-2026 05:17  98304
    </body></html>
    """
    seen_urls = []

    def fake_urlopen(req, timeout=30):
        url = req.full_url if hasattr(req, "full_url") else str(req)
        seen_urls.append(url)
        return _FakeResponse(html)

    with patch("urllib.request.urlopen", side_effect=fake_urlopen):
        found, fname, fdate, fsize = ftp.validate_snp_cluster(
            None, "Klebsiella", "PDS000005542.1", pdg_id="PDG000000012.2605"
        )

    assert found is True
    assert fname == "PDS000005542.1.tar.gz"
    assert fdate == "25-Oct-2026 05:18"
    assert fsize == 4192
    assert seen_urls == [
        "https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Klebsiella/PDG000000012.2605/SNP_trees/"
    ]


def test_download_cluster_tarball_writes_file(tmp_path):
    payload = b"fake-tarball-bytes"
    out_tar = tmp_path / "nested" / "PDS000005542.1.tar.gz"
    seen_urls = []

    def fake_urlopen(req, timeout=60):
        url = req.full_url if hasattr(req, "full_url") else str(req)
        seen_urls.append(url)
        return _FakeResponse(payload, headers={"Content-Length": str(len(payload))})

    with patch("urllib.request.urlopen", side_effect=fake_urlopen):
        ok = ftp.download_cluster_tarball(
            ftp=None,
            organism="Klebsiella",
            filename="PDS000005542.1.tar.gz",
            file_size=len(payload),
            local_tar_path=str(out_tar),
            pdg_id="PDG000000012.2605",
        )

    assert ok is True
    assert out_tar.read_bytes() == payload
    assert seen_urls == [
        "https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Klebsiella/PDG000000012.2605/SNP_trees/PDS000005542.1.tar.gz"
    ]
