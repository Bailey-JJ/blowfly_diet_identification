#!/usr/bin/env python3
"""
Taxonomic diet identification tool for blow fly gut content analysis.

Takes consensus FASTA files from ONTbarcoder and identifies vertebrate prey
using two COI fragments:
  - metazoan  : 313 bp COI fragment (filtered to vertebrate hits only)
  - vertebrate: 244 bp COI fragment

Results from both fragments are reconciled per sample into a single identification at the finest taxonomic rank both fragments support.

Blast modes:
  remote: queries ncbi blast servers via biopython. no local database needed.
          suitable for small datasets. requires internet access.

  local: runs blastn against a local database using blast+ executables.
         recommended for large datasets or hpc use.

Usage (remote mode):
    python blowfly_diet_id.py \\
        --metazoan_fasta   data/fasta/meta_qc_compliant.fasta \\
        --vertebrate_fasta data/fasta/vert_qc_compliant.fasta \\
        --demux_file       data/demux/244bp_demux.csv \\
        --tax_nodes        data/taxonomy/nodes.dmp \\
        --tax_names        data/taxonomy/names.dmp \\
        --blast_mode       remote \\
        --output_prefix    output/run1

Usage (local mode):
    python blowfly_diet_id.py \\
        --metazoan_fasta   data/fasta/meta_qc_compliant.fasta \\
        --vertebrate_fasta data/fasta/vert_qc_compliant.fasta \\
        --demux_file       data/demux/244bp_demux.csv \\
        --tax_nodes        data/taxonomy/nodes.dmp \\
        --tax_names        data/taxonomy/names.dmp \\
        --blast_mode       local \\
        --metazoan_db      data/db/metazoan_COI \\
        --vertebrate_db    data/db/vertebrate_COI \\
        --seq2tax          data/db/seq2tax.tsv \\
        --output_prefix    output/run1

You can also provide pre-run blast outfmt 6 files directly to skip the blast step:
  --metazoan_blast   output/run1_metazoan_blast.txt
  --vertebrate_blast output/run1_vertebrate_blast.txt

Example command using gut content preliminary data (Flags are moved onto separate lines to aid in readability):
    python3 scripts/blowfly_diet_id.py 
        --metazoan_fasta data/fasta/meta_qc_compliant.fasta 
        --vertebrate_fasta data/fasta/vert_qc_compliant.fasta 
        --demux_file data/demux/244bp_gut_demultiplexing_file.csv 
        --tax_nodes data/taxonomy/nodes.dmp 
        --tax_names data/taxonomy/names.dmp 
        --blast_mode remote 
        --output_prefix output/run1
"""

import argparse
import sys

from diet_id_functions import (load_taxonomy, load_seq2tax, load_demux, map_reads_to_samples, run_blast_remote, run_blast_local,
                               build_seq2tax_from_blast, parse_blast, identify_samples, reconcile, write_single_fragment, write_combined)


def parse_args() -> argparse.Namespace:
    """
    Defines and parses all command line arguments for the pipeline.

    args:
        none

    returns:
        argparse namespace containing all argument values
    """
    parser = argparse.ArgumentParser(description="blow fly diet taxonomic identifier -- COI metazoan + vertebrate", formatter_class=argparse.ArgumentDefaultsHelpFormatter,)

    input_grp = parser.add_argument_group("input sequences")
    input_grp.add_argument("--metazoan_fasta", help="consensus fasta from ontbarcoder (313 bp metazoan pool)")
    input_grp.add_argument("--vertebrate_fasta", help="consensus fasta from ontbarcoder (244 bp vertebrate pool)")
    input_grp.add_argument("--metazoan_blast", help="pre-run blast outfmt 6 for metazoan pool (skips blast step)")
    input_grp.add_argument("--vertebrate_blast", help="pre-run blast outfmt 6 for vertebrate pool (skips blast step)")

    blast_grp = parser.add_argument_group("blast mode")
    blast_grp.add_argument("--blast_mode", choices=["remote", "local"], default="remote", help=("remote: query ncbi servers via biopython, no local database needed. "
                                                                                                "local: run blastn against a local database, recommended for large datasets."),
    )
    blast_grp.add_argument("--metazoan_db", help="[local mode] path to local metazoan blast database")
    blast_grp.add_argument("--vertebrate_db", help="[local mode] path to local vertebrate blast database")
    blast_grp.add_argument("--blast_threads", type=int, default=4, help="[local mode] cpu threads for blastn")

    tax_grp = parser.add_argument_group("taxonomy")
    tax_grp.add_argument("--tax_nodes", required=True, help="ncbi taxonomy nodes.dmp")
    tax_grp.add_argument("--tax_names", required=True, help="ncbi taxonomy names.dmp")
    tax_grp.add_argument("--seq2tax", help=("tsv file: seq_id<TAB>taxid. required for local mode. "
                                            "in remote mode taxids are fetched automatically from ncbi entrez."),
    )

    io_grp = parser.add_argument_group("demux and output")
    io_grp.add_argument("--demux_file", required=True,
                        help="demultiplexing file (.xlsx, .tsv, or .csv)")
    io_grp.add_argument("--output_prefix", default="blowfly_diet",
                        help="prefix for all output files")

    filt_grp = parser.add_argument_group("filtering thresholds")
    filt_grp.add_argument("--min_identity", type=float, default=97.0,
                          help="minimum blast percent identity to retain a hit")
    filt_grp.add_argument("--min_aln_len", type=int, default=200,
                          help="minimum alignment length in bp to retain a hit")
    filt_grp.add_argument("--top_hits_pct", type=float, default=1.0,
                          help="retain hits within this many percent points of best hit")

    return parser.parse_args()


def validate_args(args: argparse.Namespace) -> None:
    """
    Checks that required argument combinations are present and exits with a message if not.

    args:
        args: parsed argparse namespace from parse_args()

    returns:
        none
    """
    has_meta = bool(args.metazoan_fasta or args.metazoan_blast)
    has_vert = bool(args.vertebrate_fasta or args.vertebrate_blast)
    if not has_meta and not has_vert:
        sys.exit("provide at least one fasta or pre-run blast file.")

    if args.blast_mode == "local":
        if args.metazoan_fasta and not args.metazoan_db:
            sys.exit("--metazoan_db required when using local mode with --metazoan_fasta")
        if args.vertebrate_fasta and not args.vertebrate_db:
            sys.exit("--vertebrate_db required when using local mode with --vertebrate_fasta")
        if not args.seq2tax:
            sys.exit("--seq2tax is required for local mode.")


def get_blast_file(fasta_arg: str, blast_arg: str, target: str, args: argparse.Namespace) -> str | None:
    """
    Returns a path to a blast outfmt 6 file, running blast first if needed.

    args:
        fasta_arg: path to input fasta, or None if not provided
        blast_arg: path to pre-run blast file, or None if not provided
        target: either 'metazoan' or 'vertebrate'
        args: full argparse namespace for settings

    returns:
        path to blast outfmt 6 file, or None if no input was provided
    """
    if blast_arg:
        print(f"  using pre-run blast file: {blast_arg}")
        return blast_arg
    if not fasta_arg:
        return None
    outfile = f"{args.output_prefix}_{target}_blast.txt"
    if args.blast_mode == "remote":
        run_blast_remote(fasta_arg, target, args.min_identity, args.min_aln_len, outfile)
    else:
        db = args.metazoan_db if target == "metazoan" else args.vertebrate_db
        run_blast_local(fasta_arg, db, args.min_identity, args.min_aln_len, outfile, args.blast_threads)
    return outfile


def main() -> None:
    """
    Runs the full blow fly diet identification pipeline end to end.

    args:
        none

    returns:
        none
    """
    args = parse_args()
    validate_args(args)

    print("\n[1/5] loading ncbi taxonomy ...")
    parent, ranks, sci_names = load_taxonomy(args.tax_nodes, args.tax_names)

    seq2tax = {}
    if args.seq2tax:
        print("[2/5] loading sequence -> taxid mapping ...")
        seq2tax = load_seq2tax(args.seq2tax)
        print(f"      {len(seq2tax):,} mappings loaded.")
    else:
        print("[2/5] no --seq2tax provided; taxids will be fetched from ncbi entrez.")

    print("[3/5] loading demultiplexing table ...")
    demux_rows = load_demux(args.demux_file)
    print(f"      {len(demux_rows)} samples found.")

    print(f"[4/5] blast ({args.blast_mode} mode) ...")
    meta_blast_file = get_blast_file(args.metazoan_fasta, args.metazoan_blast, "metazoan", args)
    vert_blast_file = get_blast_file(args.vertebrate_fasta, args.vertebrate_blast, "vertebrate", args)

    if args.blast_mode == "remote" and not args.seq2tax:
        print("  resolving accession -> taxid via ncbi entrez ...")
        for bf in [meta_blast_file, vert_blast_file]:
            if bf:
                seq2tax.update(build_seq2tax_from_blast(bf))
        print(f"  total taxid mappings: {len(seq2tax)}")

    meta_ids = {}
    vert_ids = {}

    if meta_blast_file:
        print("  processing metazoan blast results ...")
        meta_hits = parse_blast(meta_blast_file, seq2tax, args.min_identity, args.min_aln_len, args.top_hits_pct, parent)
        r2s = map_reads_to_samples(list(meta_hits.keys()), demux_rows)
        meta_ids = identify_samples(meta_hits, r2s, parent, ranks, sci_names, "metazoan_313bp")
        write_single_fragment(meta_ids, f"{args.output_prefix}_metazoan_ids.tsv", "metazoan_313bp")

    if vert_blast_file:
        print("  processing vertebrate blast results ...")
        vert_hits = parse_blast(vert_blast_file, seq2tax, args.min_identity, args.min_aln_len, args.top_hits_pct, parent)
        r2s = map_reads_to_samples(list(vert_hits.keys()), demux_rows)
        vert_ids = identify_samples(vert_hits, r2s, parent, ranks, sci_names, "vertebrate_244bp")
        write_single_fragment(vert_ids, f"{args.output_prefix}_vertebrate_ids.tsv", "vertebrate_244bp")

    print("[5/5] reconciling identifications ...")
    if meta_ids or vert_ids:
        combined = reconcile(meta_ids, vert_ids, parent, ranks, sci_names)
        write_combined(combined, meta_ids, vert_ids, f"{args.output_prefix}_combined_ids.tsv")

    print("\ndone.\n")


if __name__ == "__main__":
    main()
