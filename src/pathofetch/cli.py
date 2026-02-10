import os
import sys
import argparse
import ftplib
import logging
import tarfile
import gzip
import tempfile
import shutil
import time
from tqdm import tqdm
from importlib.metadata import version, PackageNotFoundError

# --- Configuration ---
SERVER = "ftp.ncbi.nlm.nih.gov"
BASE_PATH = "/pathogen/Results"


def get_version():
    """Dynamically fetch version from installed package metadata."""
    try:
        return version("pathofetch")
    except PackageNotFoundError:
        return "0.0.0-dev"


# --- Logging Setup ---
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(message)s",
    datefmt="%H:%M:%S",
    stream=sys.stderr,
)
logger = logging.getLogger("pathofetch")


def get_ftp_connection():
    """Establishes FTP connection and forces Binary mode."""
    try:
        ftp = ftplib.FTP(SERVER)
        ftp.login()
        ftp.voidcmd("TYPE I")
        return ftp
    except Exception as e:
        logger.error(f"FTP Connection failed: {e}")
        return None


# --- Helper Functions ---


def get_organism_list(ftp):
    """Fetches the raw list of directories in the Results folder."""
    try:
        ftp.cwd(BASE_PATH)
        return ftp.nlst()
    except Exception as e:
        logger.error(f"Failed to fetch organism list: {e}")
        return []


def get_cluster_list(ftp, organism):
    """Fetches the raw list of tarballs in the SNP_trees folder."""
    target_dir = f"{BASE_PATH}/{organism}/latest_snps/SNP_trees"
    try:
        ftp.cwd(target_dir)
        return ftp.nlst()
    except Exception as e:
        logger.error(f"Failed to fetch cluster list for {organism}: {e}")
        return []


# --- Validation Functions ---


def validate_organism(ftp, user_organism):
    """
    Checks if the user's organism exists.
    ALWAYS logs the valid list first.
    """
    logger.info("Fetching organism list from NCBI...")

    raw_list = get_organism_list(ftp)

    # FILTER: Remove non-organism files
    valid_orgs = sorted(
        [x for x in raw_list if "." not in x and x != "BioProject_Hierarchy"]
    )

    csv_list = ", ".join(valid_orgs)

    logger.info("-" * 50)
    logger.info("Available Organism Groups:")
    logger.info(csv_list)
    logger.info("-" * 50)

    if user_organism not in valid_orgs:
        logger.error(f"Organism '{user_organism}' is NOT in the list above.")
        logger.error("Please copy one of the exact names from the list.")
        return False

    logger.info(f"Organism '{user_organism}' validated.")
    return True


def validate_snp_cluster(ftp, organism, cluster_id):
    """
    Checks if the user's cluster exists.
    Extracts both the Last Modified date and file size directly from the FTP LIST output.
    Returns: (found_bool, filename, file_date, file_size)
    """
    logger.info(f"Fetching cluster list for {organism}...")

    target_dir = f"{BASE_PATH}/{organism}/latest_snps/SNP_trees"
    try:
        ftp.cwd(target_dir)
        lines = []
        ftp.retrlines("LIST", lines.append)

        valid_clusters = []
        for line in lines:
            parts = line.split()
            if len(parts) < 9:
                continue
            fname = parts[-1]
            if not fname.endswith(".tar.gz"):
                continue

            size = int(parts[4])
            date_str = " ".join(parts[5:8])

            valid_clusters.append({"filename": fname, "date": date_str, "size": size})

        count = len(valid_clusters)
        logger.info("-" * 50)
        if count > 50:
            logger.info(f"Available Clusters for {organism}: {count} found.")
            logger.info("(List is too long to display)")
            logger.info(
                f"Browse all options here: https://ftp.ncbi.nlm.nih.gov{target_dir}/"
            )
        else:
            logger.info(f"Available Clusters for {organism}:")
            logger.info(", ".join(c["filename"] for c in valid_clusters))
        logger.info("-" * 50)

        # --- Validation Logic ---
        final_cluster = None
        for c in valid_clusters:
            if (
                c["filename"] == cluster_id
                or c["filename"] == f"{cluster_id}.tar.gz"
                or c["filename"].startswith(cluster_id)
            ):
                final_cluster = c
                break

        if final_cluster:
            return (
                True,
                final_cluster["filename"],
                final_cluster["date"],
                final_cluster["size"],
            )

        logger.error(f"Cluster '{cluster_id}' was not found in the list.")
        return False, None, None, None

    except Exception as e:
        logger.error(f"Failed to fetch cluster list for {organism}: {e}")
        return False, None, None, None


# --- Core Logic ---


def calculate_distance_matrix(sequences, output_path):
    """Calculates pairwise Hamming distances."""
    n = len(sequences)
    ids = [s[0] for s in sequences]
    seqs = [s[1] for s in sequences]
    all_distances = []

    logger.info(f"Calculating distance matrix for {n} samples...")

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


def process_tarball(tar_path, output_csv_path):
    """Extracts dnapars -> Calculates Matrix."""
    temp_dir = tempfile.mkdtemp()
    try:
        with tarfile.open(tar_path, "r:gz") as tar:
            target_member = None
            for m in tar.getmembers():
                if "dnapars" in m.name and not m.name.endswith(".vcf.gz"):
                    target_member = m
                    break

            if not target_member:
                logger.warning("  ! No dnapars file found in archive.")
                return None

            tar.extract(target_member, path=temp_dir, filter='fully_trusted')
            raw_path = os.path.join(temp_dir, target_member.name)

            sequences = []
            opener = gzip.open if raw_path.endswith(".gz") else open
            with opener(raw_path, "rt", encoding="utf-8", errors="ignore") as f_in:
                _ = f_in.readline()
                for line in f_in:
                    parts = line.strip().split()
                    if len(parts) >= 2:
                        sequences.append((parts[0], "".join(parts[1:])))

            if not sequences:
                logger.error("  X No sequences found in dnapars file.")
                return None

            return calculate_distance_matrix(sequences, output_csv_path)
    except Exception as e:
        logger.error(f"Processing failed: {e}")
        return None
    finally:
        shutil.rmtree(temp_dir)


def write_qc_file(filepath, data):
    """Writes a dictionary to a key,value CSV file."""
    try:
        with open(filepath, "w", encoding="utf-8") as f:
            f.write("key,value\n")
            for k, v in data.items():
                f.write(f"{k},{v}\n")
        logger.info(f"QC file saved to:  {filepath}")
    except Exception as e:
        logger.error(f"Failed to write QC file: {e}")


def fetch_snp_matrix(
    organism, cluster_id, out_file=None, tar_file=None, qc_file_arg=None
):
    """Main Library Function."""
    start_time = time.time()

    ftp = get_ftp_connection()
    if not ftp:
        return False

    logger.info(f"--- Processing: {organism} | {cluster_id} ---")

    # 1. Validate Organism (Logs ALL organisms)
    if not validate_organism(ftp, organism):
        ftp.quit()
        return False

    # 2. Validate Cluster & Get Date
    found, filename, file_date, file_size = validate_snp_cluster(
        ftp, organism, cluster_id
    )
    if not found:
        ftp.quit()
        return False

    resolved_cluster = filename.replace(".tar.gz", "")
    target_dir = f"{BASE_PATH}/{organism}/latest_snps/SNP_trees"

    # 3. Set Defaults
    local_tar = tar_file if tar_file else filename
    out_file = out_file if out_file else f"{resolved_cluster}.snp_distance_matrix.csv"

    if os.path.dirname(local_tar):
        os.makedirs(os.path.dirname(local_tar), exist_ok=True)
    if os.path.dirname(out_file):
        os.makedirs(os.path.dirname(out_file), exist_ok=True)

    # 4. Download
    try:
        ftp.cwd(target_dir)
        ftp.voidcmd("TYPE I")

        logger.info(f"Downloading {filename} ({file_size/1024/1024:.2f} MB)...")

        with open(local_tar, "wb") as f_out:
            with tqdm(
                total=file_size, unit="B", unit_scale=True, unit_divisor=1024, ncols=80
            ) as bar:

                def callback(data):
                    f_out.write(data)
                    bar.update(len(data))

                ftp.retrbinary(f"RETR {filename}", callback)

    except Exception as e:
        logger.error(f"Download failed: {e}")
        ftp.quit()
        if os.path.exists(local_tar):
            os.remove(local_tar)
        return False

    ftp.quit()
    download_duration = time.time() - start_time

    # 5. Process
    logger.info("Generating distance matrix...")
    stats = process_tarball(local_tar, out_file)

    if stats:
        logger.info(f"Tarball saved to: {local_tar}")
        logger.info(f"Matrix saved to:  {out_file}")

        if qc_file_arg:
            qc_path = (
                f"{resolved_cluster}.qc.csv" if qc_file_arg == "AUTO" else qc_file_arg
            )
            qc_data = {
                "key": "value",
                "pathofetch_version": get_version(),
                "download_time": f"{download_duration:.2f}s",
                "organism_group": organism,
                "cluster": resolved_cluster,
                "cluster_create_date": file_date,
                "num_sample": stats["num_sample"],
                "snp_alignment_length": stats["snp_alignment_length"],
                "min_pairwise_distance": stats["min_pairwise_distance"],
                "max_pairwise_distance": stats["max_pairwise_distance"],
                "avg_pairwise_distance": stats["avg_pairwise_distance"],
                "tarball_file": os.path.basename(local_tar),
                "tarball_filesize": f"{file_size/1024/1024:.2f} MB",
                "snp_matrix_file": os.path.basename(out_file),
                "qc_file": os.path.basename(qc_path),
            }
            del qc_data["key"]
            write_qc_file(qc_path, qc_data)
        return True

    return False


def main():
    parser = argparse.ArgumentParser(
        description="Download SNP Cluster Distance Matrices"
    )

    parser.add_argument(
        "--version", "-v", action="version", version=f"%(prog)s {get_version()}"
    )

    parser.add_argument("--organism", "-o", help="Organism Group (e.g. Salmonella)")
    parser.add_argument("--cluster", "-c", help="Cluster ID (e.g. PDS000254123.2)")

    parser.add_argument("--out-file", "-f", help="Path to save output CSV")
    parser.add_argument("--tar-file", "-t", help="Path to save tar.gz")
    parser.add_argument(
        "--qc-file", "-q", nargs="?", const="AUTO", help="Save QC metrics to file"
    )

    args = parser.parse_args()

    # --- Run ---
    if not args.organism or not args.cluster:
        parser.print_help()
        sys.exit(1)

    success = fetch_snp_matrix(
        args.organism, args.cluster, args.out_file, args.tar_file, args.qc_file
    )

    if not success:
        sys.exit(1)


if __name__ == "__main__":
    main()
