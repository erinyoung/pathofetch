import logging
import os

logger = logging.getLogger("pathofetch")


def calculate_distance_matrix(sequences, output_path):
    """Calculate pairwise Hamming distances across aligned SNP sequences and return QC stats."""
    n = len(sequences)
    ids = [s[0] for s in sequences]
    seqs = [s[1] for s in sequences]
    all_distances = []

    logger.info(f"Calculating distance matrix for {n} samples...")

    out_dir = os.path.dirname(output_path)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    try:
        with open(output_path, "w", encoding="utf-8") as f:
            f.write("-" + "," + ",".join(ids) + "\n")
            for i in range(n):
                row = [ids[i]]
                seq_a = seqs[i]
                for j in range(n):
                    if i == j:
                        dist = 0
                    else:
                        seq_b = seqs[j]
                        dist = sum(1 for a, b in zip(seq_a, seq_b) if a != b)
                        if i < j:
                            all_distances.append(dist)
                    row.append(str(dist))
                f.write(",".join(row) + "\n")

        stats = {
            "num_sample": n,
            "snp_alignment_length": len(seqs[0]) if seqs else 0,
            "min_pairwise_distance": min(all_distances) if all_distances else 0,
            "max_pairwise_distance": max(all_distances) if all_distances else 0,
            "avg_pairwise_distance": (
                f"{sum(all_distances) / len(all_distances):.2f}" if all_distances else 0
            ),
        }

        logger.info("-" * 30)
        logger.info(f"QC Stats for {n} samples:")
        logger.info(f"SNP Alignment Length: {stats['snp_alignment_length']} bp")
        logger.info(
            f"Pairwise Distances:   Min={stats['min_pairwise_distance']}, Max={stats['max_pairwise_distance']}, Avg={stats['avg_pairwise_distance']}"
        )
        logger.info("-" * 30)
        return stats
    except Exception as e:
        logger.error(f"Error calculating matrix: {e}")
        return None


def write_qc_file(filepath, data):
    """Write a dictionary of QC metrics to a key,value CSV file."""
    out_dir = os.path.dirname(filepath)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    try:
        with open(filepath, "w", encoding="utf-8") as f:
            f.write("key,value\n")
            for k, v in data.items():
                f.write(f"{k},{v}\n")
        logger.info(f"QC file saved to:  {filepath}")
    except Exception as e:
        logger.error(f"Failed to write QC file: {e}")
