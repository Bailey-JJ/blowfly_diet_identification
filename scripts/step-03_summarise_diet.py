#!/usr/bin/env python3
"""
summarise_diet.py

Reads the output TSV files from blowfly_diet_id.py and produces a per-sample
summary table with one best-fit identification per sample.

Usage:
    python3 scripts/summarise_diet.py --run_prefix output/run1

Output files:
    <prefix>_diet_summary.tsv   -- one row per sample with best-fit identification
"""

import argparse
import csv
import os
import sys


def clean_sample_id(raw_id: str) -> str:
    """
    Strips ontbarcoder metadata suffix from a sample id to get the base name.

    ONTbarcoder appends metadata to sequence headers, e.g.:
        PR1_all.fa;313;25;ambs=0;estgaps=0 -> PR1
        PR_V01_all.fa;244;25;ambs=0;estgaps=0 -> PR_V01

    args:
        raw_id: raw sample id string from blast or ontbarcoder output

    returns:
        cleaned sample id string
    """
    if "_all.fa" in raw_id:
        raw_id = raw_id.split("_all.fa")[0]
    if ";" in raw_id:
        raw_id = raw_id.split(";")[0]
    return raw_id.strip()


def load_tsv(filepath: str) -> list[dict]:
    """
    Reads a tsv file and returns rows as a list of dicts.

    args:
        filepath: path to tsv file

    returns:
        list of dicts keyed by column headers, or empty list if file not found
    """
    if not os.path.exists(filepath):
        return []
    rows = []
    with open(filepath, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            rows.append(dict(row))
    return rows


def summarise(run_prefix: str) -> None:
    """
    Reads pipeline output files and writes a simplified diet summary.

    Loads the metazoan, vertebrate, and combined output files, cleans
    sample ids, and writes a single summary file with all samples retained.

    args:
        run_prefix: path prefix used for all pipeline output files
                    (e.g. 'output/run1' produces 'output/run1_combined_ids.tsv')

    returns:
        none
    """
    meta_file     = f"{run_prefix}_metazoan_ids.tsv"
    vert_file     = f"{run_prefix}_vertebrate_ids.tsv"
    combined_file = f"{run_prefix}_combined_ids.tsv"

    meta_rows     = load_tsv(meta_file)
    vert_rows     = load_tsv(vert_file)
    combined_rows = load_tsv(combined_file)

    if not combined_rows:
        sys.exit(f"could not find combined ids file: {combined_file}")

    # build lookups from single-fragment files keyed by cleaned sample id
    meta_lookup = {}
    for row in meta_rows:
        sid = clean_sample_id(row["sample_id"])
        meta_lookup[sid] = row

    vert_lookup = {}
    for row in vert_rows:
        sid = clean_sample_id(row["sample_id"])
        vert_lookup[sid] = row

    summary_rows = []

    for row in combined_rows:
        sid = clean_sample_id(row["sample_id"])
        m   = meta_lookup.get(sid, {})
        v   = vert_lookup.get(sid, {})

        summary_rows.append({
            "sample_id":            sid,
            "fly_species":          row["fly_species"],
            "final_identification": row["final_identification"],
            "rank":                 row["rank"],
            "decision_source":      row["decision_source"],
            "meta_identification":  m.get("identification", "no data"),
            "meta_best_pident":     m.get("best_pident", "N/A"),
            "vert_identification":  v.get("identification", "no data"),
            "vert_best_pident":     v.get("best_pident", "N/A"),
            "ncbi_taxid":           row["ncbi_taxid"],
        })

    out_summary = f"{run_prefix}_diet_summary.tsv"
    cols = [
        "sample_id", "fly_species",
        "final_identification", "rank", "decision_source",
        "meta_identification", "meta_best_pident",
        "vert_identification", "vert_best_pident",
        "ncbi_taxid",
    ]
    with open(out_summary, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(summary_rows)

    print(f"diet summary ({len(summary_rows)} samples) -> {out_summary}")

    # print a quick console summary
    print("\n--- results ---")
    for r in summary_rows:
        print(f"  {r['sample_id']:<12} {r['fly_species']:<20} "
              f"{r['final_identification']}")


def main() -> None:
    """
    Parses arguments and runs the summarise function.

    args:
        none

    returns:
        none
    """
    parser = argparse.ArgumentParser(
        description="summarise blow fly diet identification results",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--run_prefix", required=True,
        help="output prefix used when running blowfly_diet_id.py (e.g. output/run1)"
    )
    args = parser.parse_args()
    summarise(args.run_prefix)


if __name__ == "__main__":
    main()