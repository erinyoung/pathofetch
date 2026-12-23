import gzip
import logging
import os
import shutil
import tarfile
import tempfile

from pathofetch.matrix import calculate_distance_matrix

NEWICK_EXTENSIONS = (".newick", ".nwk", ".tree", ".treefile")

logger = logging.getLogger("pathofetch")


def extract_newick_file(tar, newick_output_path):
    """Extract *.newick_tree.newick (or matching tree file) from an open TarFile."""
    out_dir = os.path.dirname(newick_output_path)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    members = [m for m in tar.getmembers() if m.isfile()]
    target = None

    for m in members:
        if m.name.endswith(".newick_tree.newick"):
            target = m
            break

    if not target:
        for m in members:
            if m.name.lower().endswith(NEWICK_EXTENSIONS):
                target = m
                break

    if not target:
        logger.warning("  ! No Newick tree file found in archive.")
        return None

    src = tar.extractfile(target)
    if src is None:
        logger.warning(f"  ! Could not read Newick member '{target.name}'.")
        return None

    with src, open(newick_output_path, "wb") as dst:
        dst.write(src.read())

    logger.info(f"Newick tree saved to: {newick_output_path}")
    return newick_output_path


def load_dnapars_sequences(tar, temp_dir):
    """Extract and parse SNP sequences from the dnapars alignment inside an open TarFile."""
    target_member = None
    for m in tar.getmembers():
        if "dnapars" in m.name and not m.name.endswith(".vcf.gz"):
            target_member = m
            break

    if not target_member:
        logger.warning("  ! No dnapars file found in archive.")
        return []

    tar.extract(target_member, path=temp_dir, filter="fully_trusted")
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
        return []

    return sequences


def process_tarball(tar_path, output_csv_path, newick_output_path=None):
    """Extract Newick tree (if requested) and generate the SNP distance matrix CSV."""
    temp_dir = tempfile.mkdtemp()
    try:
        with tarfile.open(tar_path, "r:gz") as tar:
            if newick_output_path:
                extract_newick_file(tar, newick_output_path)

            sequences = load_dnapars_sequences(tar, temp_dir)
            if not sequences:
                return None

            return calculate_distance_matrix(sequences, output_csv_path)
    except Exception as e:
        logger.error(f"Processing failed: {e}")
        return None
    finally:
        shutil.rmtree(temp_dir)
