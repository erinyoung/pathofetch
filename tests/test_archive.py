import gzip
import io
import tarfile

from pathofetch.archive import process_tarball


def _make_cluster_tarball(tar_path, include_dnapars=True, include_newick=True):
    with tarfile.open(tar_path, "w:gz") as tf:
        if include_newick:
            nwk_bytes = b"(PDT001:0.001,PDT002:0.002);\n"
            info = tarfile.TarInfo(name="./PDS000005542.1.newick_tree.newick")
            info.size = len(nwk_bytes)
            tf.addfile(info, io.BytesIO(nwk_bytes))

        if include_dnapars:
            aln_text = "3 4\nPDT001    ACGT\nPDT002    ACGG\nPDT003    TCGT\n"
            gz_buf = io.BytesIO()
            with gzip.GzipFile(fileobj=gz_buf, mode="wb") as gz:
                gz.write(aln_text.encode("utf-8"))
            gz_bytes = gz_buf.getvalue()

            info = tarfile.TarInfo(name="./PDS000005542.1.dnapars_input.dnapars.gz")
            info.size = len(gz_bytes)
            tf.addfile(info, io.BytesIO(gz_bytes))


def test_process_tarball_extracts_newick_and_builds_matrix(tmp_path):
    tar_path = tmp_path / "PDS000005542.1.tar.gz"
    csv_path = tmp_path / "matrix.csv"
    nwk_path = tmp_path / "tree.newick"

    _make_cluster_tarball(tar_path, include_dnapars=True, include_newick=True)

    stats = process_tarball(
        str(tar_path), str(csv_path), newick_output_path=str(nwk_path)
    )

    assert stats is not None
    assert stats["num_sample"] == 3
    assert stats["snp_alignment_length"] == 4
    assert nwk_path.exists()
    assert nwk_path.read_text(encoding="utf-8") == "(PDT001:0.001,PDT002:0.002);\n"
    assert csv_path.exists()
    lines = csv_path.read_text(encoding="utf-8").strip().splitlines()
    assert lines[0] == "-,PDT001,PDT002,PDT003"
    assert lines[1] == "PDT001,0,1,1"
    assert lines[2] == "PDT002,1,0,2"
    assert lines[3] == "PDT003,1,2,0"


def test_process_tarball_missing_dnapars_returns_none(tmp_path):
    tar_path = tmp_path / "empty_aln.tar.gz"
    csv_path = tmp_path / "matrix.csv"
    _make_cluster_tarball(tar_path, include_dnapars=False, include_newick=True)

    stats = process_tarball(str(tar_path), str(csv_path))
    assert stats is None
    assert not csv_path.exists()
