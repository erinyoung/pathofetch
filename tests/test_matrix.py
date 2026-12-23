from pathofetch.matrix import calculate_distance_matrix, write_qc_file


def test_calculate_distance_matrix_and_stats(tmp_path):
    seqs = [
        ("S1", "AAAA"),
        ("S2", "AAAT"),
        ("S3", "TTTT"),
    ]
    out_csv = tmp_path / "out.csv"
    stats = calculate_distance_matrix(seqs, str(out_csv))

    assert stats == {
        "num_sample": 3,
        "snp_alignment_length": 4,
        "min_pairwise_distance": 1,
        "max_pairwise_distance": 4,
        "avg_pairwise_distance": "2.67",
    }

    rows = out_csv.read_text(encoding="utf-8").strip().splitlines()
    assert rows == [
        "-,S1,S2,S3",
        "S1,0,1,4",
        "S2,1,0,3",
        "S3,4,3,0",
    ]


def test_write_qc_file(tmp_path):
    qc_path = tmp_path / "qc.csv"
    write_qc_file(str(qc_path), {"cluster": "PDS000005542.1", "num_sample": 3})

    content = qc_path.read_text(encoding="utf-8").strip().splitlines()
    assert content == [
        "key,value",
        "cluster,PDS000005542.1",
        "num_sample,3",
    ]
