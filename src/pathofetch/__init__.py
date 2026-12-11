import logging
import os
import sys
import time
from importlib.metadata import PackageNotFoundError, version

from pathofetch.archive import process_tarball
from pathofetch.ftp import (
    download_cluster_tarball,
    get_ftp_connection,
    get_snp_trees_dir,
    normalize_organism_name,
    validate_organism,
    validate_snp_cluster,
)
from pathofetch.matrix import write_qc_file


def get_version():
    """Dynamically fetch version from installed package metadata."""
    try:
        return version("pathofetch")
    except PackageNotFoundError:
        return "0.0.0-dev"


__version__ = get_version()

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(message)s",
    datefmt="%H:%M:%S",
    stream=sys.stderr,
)
logger = logging.getLogger("pathofetch")


def fetch_snp_matrix(
    organism,
    cluster_id,
    out_file=None,
    tar_file=None,
    qc_file_arg=None,
    pdg_id=None,
    newick_file=None,
):
    """Download a SNP cluster archive, build the SNP distance matrix, and extract Newick."""
    start_time = time.time()

    ftp = get_ftp_connection()
    if not ftp:
        return False

    ftp_org = normalize_organism_name(organism)
    logger.info(f"--- Processing: {ftp_org} | {cluster_id} ---")

    if not validate_organism(ftp, organism):
        ftp.quit()
        return False

    found, filename, file_date, file_size = validate_snp_cluster(
        ftp, organism, cluster_id, pdg_id=pdg_id
    )
    if not found:
        ftp.quit()
        return False

    resolved_cluster = filename.replace(".tar.gz", "")
    target_dir = get_snp_trees_dir(ftp_org, pdg_id=pdg_id)

    local_tar = tar_file if tar_file else filename
    out_file = out_file if out_file else f"{resolved_cluster}.snp_distance_matrix.csv"
    nwk_out = newick_file if newick_file else f"{resolved_cluster}.newick_tree.newick"

    for p in (local_tar, out_file, nwk_out):
        parent = os.path.dirname(p)
        if parent:
            os.makedirs(parent, exist_ok=True)

    downloaded = download_cluster_tarball(
        ftp=ftp,
        organism=ftp_org,
        filename=filename,
        file_size=file_size,
        local_tar_path=local_tar,
        pdg_id=pdg_id,
    )
    ftp.quit()

    if not downloaded:
        return False

    download_duration = time.time() - start_time

    logger.info(f"Generating distance matrix from {target_dir}/{filename}...")
    stats = process_tarball(local_tar, out_file, newick_output_path=nwk_out)

    if stats:
        logger.info(f"Tarball saved to: {local_tar}")
        logger.info(f"Matrix saved to:  {out_file}")

        if qc_file_arg:
            qc_path = (
                f"{resolved_cluster}.qc.csv" if qc_file_arg == "AUTO" else qc_file_arg
            )
            qc_data = {
                "pathofetch_version": get_version(),
                "download_time": f"{download_duration:.2f}s",
                "organism_group": ftp_org,
                "cluster": resolved_cluster,
                "cluster_create_date": file_date,
                "num_sample": stats["num_sample"],
                "snp_alignment_length": stats["snp_alignment_length"],
                "min_pairwise_distance": stats["min_pairwise_distance"],
                "max_pairwise_distance": stats["max_pairwise_distance"],
                "avg_pairwise_distance": stats["avg_pairwise_distance"],
                "tarball_file": os.path.basename(local_tar),
                "tarball_filesize": f"{file_size / 1024 / 1024:.2f} MB",
                "snp_matrix_file": os.path.basename(out_file),
                "newick_file": os.path.basename(nwk_out),
                "qc_file": os.path.basename(qc_path),
            }
            write_qc_file(qc_path, qc_data)
        return True

    return False


__all__ = ["__version__", "fetch_snp_matrix", "get_version"]
