import argparse
import sys

from pathofetch import fetch_snp_matrix, get_version


def build_parser():
    parser = argparse.ArgumentParser(
        description="Download SNP Cluster Distance Matrices and Newick Trees"
    )
    parser.add_argument(
        "--version", "-v", action="version", version=f"%(prog)s {get_version()}"
    )
    parser.add_argument("--organism", "-o", help="Organism Group (e.g. Klebsiella)")
    parser.add_argument("--cluster", "-c", help="Cluster ID (e.g. PDS000254123.2)")
    parser.add_argument(
        "--pdg", help="Optional PDG release ID (e.g. PDG000000012.2605)"
    )
    parser.add_argument(
        "--newick-file", "-n", help="Path to save extracted Newick tree"
    )
    parser.add_argument("--out-file", "-f", help="Path to save output CSV")
    parser.add_argument("--tar-file", "-t", help="Path to save tar.gz")
    parser.add_argument(
        "--qc-file", "-q", nargs="?", const="AUTO", help="Save QC metrics to file"
    )
    return parser


def main():
    parser = build_parser()
    args = parser.parse_args()

    if not args.organism or not args.cluster:
        parser.print_help()
        sys.exit(1)

    success = fetch_snp_matrix(
        organism=args.organism,
        cluster_id=args.cluster,
        out_file=args.out_file,
        tar_file=args.tar_file,
        qc_file_arg=args.qc_file,
        pdg_id=args.pdg,
        newick_file=args.newick_file,
    )

    if not success:
        sys.exit(1)


if __name__ == "__main__":
    main()
