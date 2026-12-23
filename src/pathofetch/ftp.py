from html.parser import HTMLParser
import logging
import os
import re
import urllib.parse
import urllib.request
from tqdm import tqdm

BASE_URL = "https://ftp.ncbi.nlm.nih.gov"
BASE_PATH = "/pathogen/Results"

logger = logging.getLogger("pathofetch")


class _HrefParser(HTMLParser):
    """Extract href links and text from NCBI HTTPS directory index pages."""

    def __init__(self):
        super().__init__()
        self.entries = []
        self._current_href = None
        self._text_parts = []

    def handle_starttag(self, tag, attrs):
        if tag.lower() == "a":
            attrs_dict = dict(attrs)
            self._current_href = attrs_dict.get("href")
            self._text_parts = []

    def handle_data(self, data):
        if self._current_href is not None:
            self._text_parts.append(data)

    def handle_endtag(self, tag):
        if tag.lower() == "a" and self._current_href is not None:
            text = "".join(self._text_parts).strip()
            self.entries.append((self._current_href, text))
            self._current_href = None
            self._text_parts = []


def normalize_organism_name(organism):
    """Normalize organism group string for NCBI path lookup."""
    return str(organism).strip().replace(" ", "_")


def get_snp_trees_dir(ftp_organism, pdg_id=None):
    """Return the SNP_trees path for a specific PDG release or latest_snps."""
    org = normalize_organism_name(ftp_organism)
    if pdg_id and str(pdg_id).strip() and str(pdg_id).strip().upper() != "NA":
        return f"{BASE_PATH}/{org}/{str(pdg_id).strip()}/SNP_trees"
    return f"{BASE_PATH}/{org}/latest_snps/SNP_trees"


def _build_url(remote_path):
    """Build a full HTTPS URL from a remote path under BASE_URL."""
    clean_path = "/" + remote_path.lstrip("/")
    return urllib.parse.urljoin(BASE_URL, clean_path)


def _parse_size(raw_size):
    """Parse human-readable or integer byte sizes from directory listings."""
    if not raw_size or raw_size == "-":
        return 0
    raw_size = raw_size.upper()
    multipliers = {"K": 1024, "M": 1024**2, "G": 1024**3}
    for suffix, mult in multipliers.items():
        if raw_size.endswith(suffix):
            try:
                return int(float(raw_size[:-1]) * mult)
            except ValueError:
                return 0
    try:
        return int(raw_size)
    except ValueError:
        return 0


def _fetch_dir_listing(remote_dir, timeout=30):
    """
    Fetch directory listing from NCBI HTTPS index.
    Returns list of dicts: {"name": str, "is_dir": bool, "size": int, "date": str}
    """
    url = _build_url(remote_dir).rstrip("/") + "/"
    req = urllib.request.Request(url, headers={"User-Agent": "pathofetch"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        html = resp.read().decode("utf-8", errors="replace")

    parser = _HrefParser()
    parser.feed(html)

    lines = html.splitlines()
    items = []
    for href, _text in parser.entries:
        if not href or href in {"../", "/"} or href.startswith("?"):
            continue
        name = urllib.parse.unquote(href).strip("/")
        if not name or "/" in name:
            continue
        is_dir = href.endswith("/")

        size = 0
        date_str = ""
        matching_line = next(
            (
                line
                for line in lines
                if f'href="{href}"' in line or f"href='{href}'" in line
            ),
            None,
        )
        if matching_line and "</a>" in matching_line:
            after_link = matching_line.split("</a>", 1)[1]
            tail = re.sub(r"<[^>]+>", " ", after_link).strip()
            parts = tail.rsplit(None, 1)
            if len(parts) == 2 and re.fullmatch(
                r"[0-9]+(?:\.[0-9]+)?[KMG]?|-", parts[1], flags=re.IGNORECASE
            ):
                date_str = parts[0].strip()
                size = _parse_size(parts[1])
            elif tail:
                date_str = tail

        items.append({"name": name, "is_dir": is_dir, "size": size, "date": date_str})

    return items


def get_organism_list(ftp=None):
    """Fetch raw organism directory names under BASE_PATH."""
    try:
        entries = _fetch_dir_listing(BASE_PATH)
        return [e["name"] for e in entries]
    except Exception as e:
        logger.error(f"Failed to fetch organism list: {e}")
        return []


def get_cluster_list(ftp, organism, pdg_id=None):
    """Fetch raw filenames in the target SNP_trees folder."""
    target_dir = get_snp_trees_dir(organism, pdg_id=pdg_id)
    try:
        entries = _fetch_dir_listing(target_dir)
        return [e["name"] for e in entries]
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
        entries = _fetch_dir_listing(target_dir)
        valid_clusters = [
            {
                "filename": e["name"],
                "date": e["date"],
                "size": e["size"],
            }
            for e in entries
            if e["name"].endswith(".tar.gz")
        ]

        count = len(valid_clusters)
        logger.info("-" * 50)
        if count > 50:
            logger.info(f"Available Clusters for {ftp_org}: {count} found.")
            logger.info("(List is too long to display)")
            logger.info(f"Browse all options here: {BASE_URL}{target_dir}/")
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


def download_cluster_tarball(
    ftp, organism, filename, file_size, local_tar_path, pdg_id=None, timeout=60
):
    """Download a cluster .tar.gz archive from SNP_trees to local_tar_path over HTTPS."""
    target_dir = get_snp_trees_dir(organism, pdg_id=pdg_id)
    url = f"{BASE_URL}{target_dir}/{filename}"

    parent = os.path.dirname(local_tar_path)
    if parent:
        os.makedirs(parent, exist_ok=True)

    try:
        req = urllib.request.Request(url, headers={"User-Agent": "pathofetch"})
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            header_len = resp.headers.get("Content-Length")
            total = (
                int(header_len)
                if header_len and header_len.isdigit()
                else (file_size or None)
            )
            logger.info(
                f"Downloading {filename}"
                + (f" ({total / 1024 / 1024:.2f} MB)..." if total else "...")
            )

            with open(local_tar_path, "wb") as f_out:
                with tqdm(
                    total=total,
                    unit="B",
                    unit_scale=True,
                    unit_divisor=1024,
                    ncols=80,
                ) as bar:
                    while True:
                        chunk = resp.read(65536)
                        if not chunk:
                            break
                        f_out.write(chunk)
                        bar.update(len(chunk))

        return True
    except Exception as e:
        logger.error(f"Download failed: {e}")
        if os.path.exists(local_tar_path):
            os.remove(local_tar_path)
        return False
