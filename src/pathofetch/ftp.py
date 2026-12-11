import ftplib
import logging
import os
from tqdm import tqdm

SERVER = "ftp.ncbi.nlm.nih.gov"
BASE_PATH = "/pathogen/Results"

logger = logging.getLogger("pathofetch")


def normalize_organism_name(organism):
    """Normalize organism group string for FTP path lookup."""
    return str(organism).strip().replace(" ", "_")


def get_snp_trees_dir(ftp_organism, pdg_id=None):
    """Return the SNP_trees FTP path for a specific PDG release or latest_snps."""
    org = normalize_organism_name(ftp_organism)
    if pdg_id and str(pdg_id).strip() and str(pdg_id).strip().upper() != "NA":
        return f"{BASE_PATH}/{org}/{str(pdg_id).strip()}/SNP_trees"
    return f"{BASE_PATH}/{org}/latest_snps/SNP_trees"


def get_ftp_connection():
    """Establish an FTP connection to NCBI Pathogen Detection in binary mode."""
    try:
        ftp = ftplib.FTP(SERVER)
        ftp.login()
        ftp.voidcmd("TYPE I")
        return ftp
    except Exception as e:
        logger.error(f"FTP Connection failed: {e}")
        return None


def get_organism_list(ftp):
    """Fetch raw directory/entry names under BASE_PATH."""
    try:
        ftp.cwd(BASE_PATH)
        return ftp.nlst()
    except Exception as e:
        logger.error(f"Failed to fetch organism list: {e}")
        return []


def get_cluster_list(ftp, organism, pdg_id=None):
    """Fetch raw filenames in the target SNP_trees folder."""
    target_dir = get_snp_trees_dir(organism, pdg_id=pdg_id)
    try:
        ftp.cwd(target_dir)
        return ftp.nlst()
    except Exception as e:
        logger.error(f"Failed to fetch cluster list for {organism}: {e}")
        return []


def validate_organism(ftp, user_organism):
    """
    Check if the given organism group exists under BASE_PATH.
    Always logs available organism groups first.
    """
    logger.info("Fetching organism list from NCBI...")

    raw_list = get_organism_list(ftp)
    valid_orgs = sorted(
        [x for x in raw_list if "." not in x and x != "BioProject_Hierarchy"]
    )

    logger.info("-" * 50)
    logger.info("Available Organism Groups:")
    logger.info(", ".join(valid_orgs))
    logger.info("-" * 50)

    ftp_org = normalize_organism_name(user_organism)
    if ftp_org not in valid_orgs:
        logger.error(f"Organism '{ftp_org}' is NOT in the list above.")
        logger.error("Please copy one of the exact names from the list.")
        return False

    logger.info(f"Organism '{ftp_org}' validated.")
    return True


def validate_snp_cluster(ftp, organism, cluster_id, pdg_id=None):
    """
    Check if cluster_id exists in the target SNP_trees directory.
    Returns: (found_bool, filename, file_date, file_size)
    """
    ftp_org = normalize_organism_name(organism)
    target_dir = get_snp_trees_dir(ftp_org, pdg_id=pdg_id)
    logger.info(f"Fetching cluster list for {ftp_org} in {target_dir}...")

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
            logger.info(f"Available Clusters for {ftp_org}: {count} found.")
            logger.info("(List is too long to display)")
            logger.info(
                f"Browse all options here: https://ftp.ncbi.nlm.nih.gov{target_dir}/"
            )
        else:
            logger.info(f"Available Clusters for {ftp_org}:")
            logger.info(", ".join(c["filename"] for c in valid_clusters))
        logger.info("-" * 50)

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

        logger.error(f"Cluster '{cluster_id}' was not found in {target_dir}.")
        return False, None, None, None

    except Exception as e:
        logger.error(f"Failed to fetch cluster list for {ftp_org}: {e}")
        return False, None, None, None


def download_cluster_tarball(ftp, organism, filename, file_size, local_tar_path, pdg_id=None):
    """Download a cluster .tar.gz archive from SNP_trees to local_tar_path."""
    target_dir = get_snp_trees_dir(organism, pdg_id=pdg_id)
    parent = os.path.dirname(local_tar_path)
    if parent:
        os.makedirs(parent, exist_ok=True)

    try:
        ftp.cwd(target_dir)
        ftp.voidcmd("TYPE I")

        logger.info(f"Downloading {filename} ({file_size / 1024 / 1024:.2f} MB)...")

        with open(local_tar_path, "wb") as f_out:
            with tqdm(
                total=file_size,
                unit="B",
                unit_scale=True,
                unit_divisor=1024,
                ncols=80,
            ) as bar:

                def callback(data):
                    f_out.write(data)
                    bar.update(len(data))

                ftp.retrbinary(f"RETR {filename}", callback)

        return True
    except Exception as e:
        logger.error(f"Download failed: {e}")
        if os.path.exists(local_tar_path):
            os.remove(local_tar_path)
        return False