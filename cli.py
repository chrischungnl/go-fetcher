import argparse
import os
import sys
from pathlib import Path


def load_ids_from_file(filepath):
    with open(filepath, "r") as f:
        return [line.strip() for line in f if line.strip()]


def main():
    parser = argparse.ArgumentParser(
        prog="go_fetcher",
        description=(
            "Fetch GO annotations from QuickGO for UniProt IDs.\n\n"
            "ID formats supported:\n"
            "  Q12330              UniProt accession\n"
            "  3JCM                PDB entry (requires --pdb-enrichment)\n"
            "  3JCM:B              PDB entry + chain\n"
            "  3JCM:B+Q12330       PDB entry + chain + explicit UniProt mapping"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter
    )

    input_group = parser.add_mutually_exclusive_group(required=True)
    input_group.add_argument(
        "--file", "-f", metavar="FILE",
        help="Path to a .txt file containing one ID per line."
    )
    input_group.add_argument(
        "--ids", "-i", nargs="+", metavar="ID",
        help="One or more IDs provided directly on the command line."
    )

    parser.add_argument(
        "--output-dir", "-o", metavar="DIR", default=".",
        help="Directory to write output files (default: current directory)."
    )
    parser.add_argument(
        "--output-name", "-n", metavar="NAME", default="go_results",
        help="Base name for output CSV files (default: go_results)."
    )
    parser.add_argument(
        "--pdb-enrichment", action="store_true",
        help="Enable PDB GO enrichment. Allows PDB IDs in the input list."
    )
    parser.add_argument(
        "--fetch-parents", action="store_true",
        help=(
            "Expand each GO term with all its ancestor terms from the GO DAG. "
            "Adds a Term_Type column (original / parent). "
            "The go-basic.obo file will be downloaded automatically if not present."
        )
    )
    parser.add_argument(
        "--compute-distance", action="store_true",
        help=(
            "Calculate Wang DAG distance between each parent and child term. "
            "Only active when --fetch-parents is also set. "
            "Adds a DAG_Distance column. Keeps the lowest distance for parent duplicates."
        )
    )

    args = parser.parse_args()

    if args.file:
        if not os.path.isfile(args.file):
            print(f"[ERROR] File not found: {args.file}")
            sys.exit(1)
        input_ids = load_ids_from_file(args.file)
    else:
        input_ids = args.ids

    if not input_ids:
        print("[ERROR] No IDs provided.")
        sys.exit(1)

    print(f"Loaded {len(input_ids)} ID(s).")
    print(f"PDB enrichment  : {'enabled' if args.pdb_enrichment else 'disabled'}")
    print(f"Fetch parents   : {'enabled' if args.fetch_parents else 'disabled'}")
    print(f"Compute distance: {'enabled' if args.compute_distance else 'disabled'}\n")

    from core import process_protein_list
    annotations_df, summary_df = process_protein_list(
        input_ids,
        pdb_enrichment=args.pdb_enrichment,
        fetch_parents=args.fetch_parents,
        compute_distance=args.compute_distance,
        progress_callback=print
    )

    if annotations_df.empty:
        print("\nNo annotations retrieved.")
        sys.exit(0)

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    ann_path = out_dir / f"{args.output_name}_annotations.csv"
    sum_path = out_dir / f"{args.output_name}_summary.csv"

    annotations_df.to_csv(ann_path, index=False)
    summary_df.to_csv(sum_path, index=False)

    print(f"\nSaved annotations : {ann_path}")
    print(f"Saved summary     : {sum_path}")
    print(f"\nSummary:\n{summary_df.to_string(index=False)}")


if __name__ == "__main__":
    main()
