"""
diet_id_functions.py
All functions used by blowfly_diet_id.py for taxonomic diet identification
of blow flies using dual COI amplicons (313 bp metazoan, 244 bp vertebrate).

Dependencies: biopython, openpyxl
"""

import csv
import os
import subprocess
import sys
import time
from collections import defaultdict

try:
    import openpyxl
    HAS_OPENPYXL = True
except ImportError:
    HAS_OPENPYXL = False

try:
    from Bio.Blast import NCBIWWW, NCBIXML
    HAS_BIOPYTHON = True
except ImportError:
    HAS_BIOPYTHON = False


# taxonomic ranks from finest to coarsest
RANKS_OF_INTEREST = ["species", "genus", "family", "order", "class", "phylum", "kingdom"]
RANK_PRIORITY = {r: i for i, r in enumerate(RANKS_OF_INTEREST)}

# taxid for Vertebrata -- used to filter metazoan blast results to vertebrates only
VERTEBRATA_TAXID = 7742

# two-letter sample prefix to fly species name
FLY_CODE = {
    "CM": "Calliphora (CM)",
    "PR": "Phormia (PR)",
    "CO": "Cochliomyia (CO)",
    "LU": "Lucilia (LU)",
    "SA": "Sarcophaga (SA)",
}

# entrez queries to restrict remote blast searches by target group
ENTREZ_QUERY = {
    "metazoan":   "Vertebrata[Organism]",
    "vertebrate": "Vertebrata[Organism]",
}


# Taxonomy functions

def load_taxonomy(nodes_file: str, names_file: str) -> tuple[dict, dict, dict]:
    """
    Loads ncbi taxonomy nodes and names into memory.

    args:
        nodes_file: path to nodes.dmp from ncbi taxdump
        names_file: path to names.dmp from ncbi taxdump

    returns:
        parent: dict mapping taxid to parent taxid
        ranks: dict mapping taxid to rank string
        sci_names: dict mapping taxid to scientific name
    """
    print("  loading taxonomy nodes ...", flush=True)
    parent, ranks = {}, {}
    with open(nodes_file, encoding="utf-8") as fh:
        for line in fh:
            parts = [p.strip() for p in line.split("|")]
            taxid, par, rank = int(parts[0]), int(parts[1]), parts[2]
            parent[taxid] = par
            ranks[taxid] = rank

    print("  loading taxonomy names ...", flush=True)
    sci_names = {}
    with open(names_file, encoding="utf-8") as fh:
        for line in fh:
            parts = [p.strip() for p in line.split("|")]
            taxid, name, name_class = int(parts[0]), parts[1], parts[3]
            if name_class == "scientific name":
                sci_names[taxid] = name

    return parent, ranks, sci_names


def load_seq2tax(seq2tax_file: str) -> dict[str, int]:
    """
    Loads a two-column tsv mapping sequence ids to ncbi taxids.

    args:
        seq2tax_file: path to tsv with columns seq_id and taxid

    returns:
        dict mapping sequence id strings to integer taxids
    """
    mapping = {}
    with open(seq2tax_file, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) >= 2:
                try:
                    mapping[parts[0]] = int(parts[1])
                except ValueError:
                    pass
    return mapping


def get_lineage(taxid: int, parent: dict, ranks: dict) -> dict[str, int]:
    """
    Walks up the taxonomy tree from a taxid and returns ranks of interest.

    args:
        taxid: ncbi taxid to start from
        parent: dict mapping taxid to parent taxid
        ranks: dict mapping taxid to rank string

    returns:
        dict mapping rank strings (e.g. 'species', 'genus') to taxids
    """
    lineage = {}
    visited = set()
    current = taxid
    while current not in visited and current in parent:
        visited.add(current)
        rank = ranks.get(current, "no rank")
        if rank in RANK_PRIORITY:
            lineage[rank] = current
        if parent[current] == current:
            break
        current = parent[current]
    return lineage


def is_vertebrate(taxid: int, parent: dict) -> bool:
    """
    Checks whether a taxid falls within vertebrata by walking up the tree.

    args:
        taxid: ncbi taxid to check
        parent: dict mapping taxid to parent taxid

    returns:
        true if vertebrata is an ancestor of the taxid, false otherwise
    """
    visited = set()
    current = taxid
    while current not in visited and current in parent:
        visited.add(current)
        if current == VERTEBRATA_TAXID:
            return True
        if parent[current] == current:
            break
        current = parent[current]
    return False


# FASTA functions

def parse_fasta(fasta_file: str) -> dict[str, str]:
    """
    Reads a fasta file and returns sequences keyed by their id.

    args:
        fasta_file: path to fasta file

    returns:
        dict mapping sequence id to sequence string
    """
    seqs = {}
    current_id = None
    current_seq = []
    with open(fasta_file, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if current_id:
                    seqs[current_id] = "".join(current_seq)
                current_id = line[1:].split()[0]
                current_seq = []
            else:
                current_seq.append(line)
    if current_id:
        seqs[current_id] = "".join(current_seq)
    return seqs


# BLAST functions

def run_blast_remote(fasta_file: str, target: str, min_identity: float, min_aln_len: int, blast_outfile: str) -> str:
    """
    Queries ncbi blast remotely for each sequence in the fasta file.

    args:
        fasta_file: path to input fasta file
        target: either 'metazoan' or 'vertebrate', controls entrez query filter
        min_identity: minimum percent identity to retain a hit
        min_aln_len: minimum alignment length in bp to retain a hit
        blast_outfile: path to write outfmt 6 results

    returns:
        path to the written blast outfmt 6 file
    """
    if not HAS_BIOPYTHON:
        sys.exit("biopython is required for remote blast.  pip install biopython")

    sequences = parse_fasta(fasta_file)
    print(f"    {len(sequences)} sequences to blast remotely against ncbi "
          f"({ENTREZ_QUERY[target]}) ...")
    print("    note: remote blast can take 30-120 s per query. "
          "use --blast_mode local for >20 sequences.")

    outfmt6_rows = []

    for i, (seq_id, seq) in enumerate(sequences.items(), 1):
        print(f"    [{i}/{len(sequences)}] blasting {seq_id} ...", flush=True)
        try:
            result_handle = NCBIWWW.qblast(
                program="blastn",
                database="nt",
                sequence=seq,
                entrez_query=ENTREZ_QUERY[target],
                hitlist_size=50,
                alignments=50,
                descriptions=50,
                perc_ident=int(min_identity - 5),
                filter="F",
            )
            blast_records = list(NCBIXML.parse(result_handle))
            result_handle.close()

            for record in blast_records:
                for alignment in record.alignments:
                    for hsp in alignment.hsps:
                        pident = 100.0 * hsp.identities / hsp.align_length
                        aln_len = hsp.align_length
                        if pident < min_identity or aln_len < min_aln_len:
                            continue
                        sseqid = alignment.accession.strip()
                        outfmt6_rows.append([
                            seq_id, sseqid,
                            f"{pident:.2f}", str(aln_len),
                            str(getattr(hsp, "mismatches", 0)),
                            str(getattr(hsp, "gaps", 0)),
                            str(hsp.query_start), str(hsp.query_end),
                            str(hsp.sbjct_start), str(hsp.sbjct_end),
                            str(hsp.expect), str(hsp.score),
                        ])
        except Exception as exc:
            print(f"    warning: blast failed for {seq_id}: {exc}")

        if i < len(sequences):
            time.sleep(3)

    with open(blast_outfile, "w", encoding="utf-8") as fh:
        for row in outfmt6_rows:
            fh.write("\t".join(row) + "\n")

    print(f"    remote blast complete. {len(outfmt6_rows)} hits -> {blast_outfile}")
    return blast_outfile


def run_blast_local(fasta_file: str, db_path: str, min_identity: float, min_aln_len: int, blast_outfile: str, threads: int = 4) -> str:
    """
    Runs blastn locally against a pre-built database using blast+ executables.

    args:
        fasta_file: path to input fasta file
        db_path: path to local blast database (without file extension)
        min_identity: minimum percent identity threshold for filtering
        min_aln_len: minimum alignment length in bp for filtering
        blast_outfile: path to write outfmt 6 results
        threads: number of cpu threads to use

    returns:
        path to the written blast outfmt 6 file
    """
    try:
        subprocess.run(["blastn", "-version"], capture_output=True, check=True)
    except (FileNotFoundError, subprocess.CalledProcessError):
        sys.exit(
            "blastn not found in PATH.\n"
            "install ncbi blast+: https://www.ncbi.nlm.nih.gov/books/NBK153387/\n"
            "or use --blast_mode remote for small datasets."
        )

    cmd = [
        "blastn",
        "-query", fasta_file,
        "-db", db_path,
        "-out", blast_outfile,
        "-outfmt", "6",
        "-perc_identity", str(int(min_identity - 5)),
        "-max_target_seqs", "50",
        "-num_threads", str(threads),
    ]
    print(f"    running: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        sys.exit(f"blastn failed:\n{result.stderr}")
    print(f"    local blast complete -> {blast_outfile}")
    return blast_outfile


def build_seq2tax_from_blast(blast_outfile: str) -> dict[str, int]:
    """
    Fetches taxids from ncbi entrez for accessions found in a blast outfmt 6 file.

    args:
        blast_outfile: path to blast outfmt 6 file containing subject accessions

    returns:
        dict mapping accession strings to integer ncbi taxids
    """
    if not HAS_BIOPYTHON:
        return {}

    from Bio import Entrez
    Entrez.email = os.environ.get("NCBI_EMAIL", "blowfly_diet_id@example.com")

    accessions = set()
    with open(blast_outfile, encoding="utf-8") as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) >= 2:
                accessions.add(parts[1].rsplit(".", 1)[0])

    if not accessions:
        return {}

    print(f"    fetching taxids for {len(accessions)} accessions from ncbi ...",
          flush=True)

    mapping = {}
    for i in range(0, len(accessions), 200):
        batch = list(accessions)[i: i + 200]
        try:
            handle = Entrez.efetch(
                db="nucleotide", id=",".join(batch),
                rettype="gb", retmode="xml"
            )
            records = Entrez.read(handle)
            handle.close()
            for rec in records:
                acc = rec.get("GBSeq_accession-version", "")
                for feat in rec.get("GBSeq_feature-table", []):
                    if feat.get("GBFeature_key") == "source":
                        for qual in feat.get("GBFeature_quals", []):
                            if qual.get("GBQualifier_name") == "db_xref":
                                val = qual.get("GBQualifier_value", "")
                                if val.startswith("taxon:"):
                                    try:
                                        tid = int(val.split(":", 1)[1])
                                        mapping[acc] = tid
                                        mapping[acc.rsplit(".", 1)[0]] = tid
                                    except ValueError:
                                        pass
        except Exception as exc:
            print(f"    warning: entrez fetch failed for batch {i}: {exc}")
        time.sleep(0.35)

    print(f"    taxids retrieved for {len(mapping)} accessions.")
    return mapping


def parse_blast(blast_file: str, seq2tax: dict, min_identity: float, min_aln_len: int, top_hits_pct: float, parent: dict) -> dict[str, list]:
    """
    Parses a blast outfmt 6 file and returns filtered top hits per query.
    Filters hits by identity and alignment length, then keeps only hits within top_hits_pct of the best hit. 
    Hits with no taxid mapping or that are non-vertebrate are discarded.

    args:
        blast_file: path to blast outfmt 6 file
        seq2tax: dict mapping sequence ids to taxids
        min_identity: minimum percent identity to retain a hit
        min_aln_len: minimum alignment length in bp to retain a hit
        top_hits_pct: retain hits within this many percent points of best hit
        parent: dict mapping taxid to parent taxid (used for vertebrate filter)

    returns:
        dict mapping query ids to lists of hit dicts with keys:
        sseqid, pident, length, evalue, bitscore, taxid
    """
    raw_hits: dict = defaultdict(list)

    with open(blast_file, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 12:
                continue
            qid = cols[0]
            sid = cols[1]
            try:
                pident   = float(cols[2])
                aln_len  = int(cols[3])
                evalue   = float(cols[10])
                bitscore = float(cols[11])
            except ValueError:
                continue

            if pident < min_identity or aln_len < min_aln_len:
                continue

            taxid = seq2tax.get(sid) or seq2tax.get(sid.rsplit(".", 1)[0])
            if taxid is None:
                continue

            # skip non-vertebrate hits from metazoan fragment
            if not is_vertebrate(taxid, parent):
                continue

            raw_hits[qid].append({
                "sseqid":   sid,
                "pident":   pident,
                "length":   aln_len,
                "evalue":   evalue,
                "bitscore": bitscore,
                "taxid":    taxid,
            })

    filtered = {}
    for qid, hits in raw_hits.items():
        if not hits:
            continue
        best_pident = max(h["pident"] for h in hits)
        threshold = best_pident - top_hits_pct
        filtered[qid] = [h for h in hits if h["pident"] >= threshold]

    return filtered


# Demultiplexing functions

def load_demux(demux_file: str) -> list[dict]:
    """
    Loads a demultiplexing table from an excel, tsv, or csv file.

    args:
        demux_file: path to demultiplexing file (.xlsx, .tsv, or .csv)

    returns:
        list of dicts, one per sample row, keyed by column headers
    """
    ext = os.path.splitext(demux_file)[1].lower()
    rows = []

    if ext in (".xlsx", ".xls"):
        if not HAS_OPENPYXL:
            sys.exit("openpyxl is required to read excel files.  pip install openpyxl")
        wb = openpyxl.load_workbook(demux_file, data_only=True)
        ws = wb.active
        headers = None
        for row in ws.iter_rows(values_only=True):
            if headers is None:
                headers = [str(c).strip() if c is not None else "" for c in row]
                continue
            rows.append({headers[i]: (str(v).strip() if v is not None else "")
                         for i, v in enumerate(row)})
    else:
        delimiter = "\t" if ext == ".tsv" else ","
        with open(demux_file, newline="", encoding="utf-8") as fh:
            reader = csv.DictReader(fh, delimiter=delimiter)
            for row in reader:
                rows.append({k.strip(): v.strip() for k, v in row.items()})

    return rows


def clean_query_id(qid: str) -> str:
    """
    Strips ontbarcoder metadata suffix from a query id to get the base sample name.

    ONTbarcoder appends metadata to sequence headers, e.g.:
        PR1_all.fa;313;25;ambs=0;estgaps=0 -> PR1
        PR_V01_all.fa;244;25;ambs=0;estgaps=0 -> PR_V01

    args:
        qid: raw query id string from blast output

    returns:
        cleaned sample id string
    """
    # strip _all.fa and everything after it
    if "_all.fa" in qid:
        qid = qid.split("_all.fa")[0]
    # strip any remaining semicolon-delimited metadata
    if ";" in qid:
        qid = qid.split(";")[0]
    return qid.strip()


def map_reads_to_samples(query_ids: list[str], demux_rows: list[dict]) -> dict[str, str]:
    """
    Maps blast query ids back to sample ids using the demultiplexing table.
    Cleans ontbarcoder-style query ids first, then tries exact match, then prefix matching for ids like CM_V01_consensus.

    args:
        query_ids: list of query sequence ids from blast results
        demux_rows: list of dicts from load_demux()

    returns:
        dict mapping original query ids to cleaned sample ids
    """
    sample_col = list(demux_rows[0].keys())[0]
    known_samples = {row[sample_col] for row in demux_rows}
    mapping = {}
    for qid in query_ids:
        cleaned = clean_query_id(qid)

        # exact match on cleaned id
        if cleaned in known_samples:
            mapping[qid] = cleaned
            continue

        # try two-part prefix match (e.g. CM_V01 from CM_V01_consensus)
        parts = cleaned.split("_")
        if len(parts) >= 2:
            prefix = parts[0] + "_" + parts[1]
            if prefix in known_samples:
                mapping[qid] = prefix
                continue

        # fall back to startswith match
        candidates = [s for s in known_samples if cleaned.startswith(s)]
        mapping[qid] = candidates[0] if len(candidates) == 1 else cleaned

    return mapping


# ── lca and identification ──────────────────────────────────────────────────

def lca_of_hits(hits: list[dict], parent: dict, ranks: dict, sci_names: dict) -> dict:
    """
    Computes the lowest common ancestor across a set of blast hits.

    args:
        hits: list of hit dicts from parse_blast()
        parent: dict mapping taxid to parent taxid
        ranks: dict mapping taxid to rank string
        sci_names: dict mapping taxid to scientific name

    returns:
        dict with keys: taxid, rank, name, resolution_level, lineage
    """
    if not hits:
        return {"taxid": None, "rank": "unidentified", "name": "unidentified",
                "resolution_level": 99, "lineage": {}}

    unique_taxids = list({h["taxid"] for h in hits})
    lineages = [get_lineage(tid, parent, ranks) for tid in unique_taxids]

    if len(unique_taxids) == 1:
        lin = lineages[0]
        for rank in RANKS_OF_INTEREST:
            if rank in lin:
                tid = lin[rank]
                return {
                    "taxid": tid,
                    "rank": rank,
                    "name": sci_names.get(tid, f"taxid:{tid}"),
                    "resolution_level": RANK_PRIORITY[rank],
                    "lineage": {r: sci_names.get(lin[r], f"taxid:{lin[r]}")
                                for r in lin}}

    for rank in RANKS_OF_INTEREST:
        ids_at_rank = [lin.get(rank) for lin in lineages]
        ids_at_rank = [i for i in ids_at_rank if i is not None]
        if ids_at_rank and len(set(ids_at_rank)) == 1:
            tid = ids_at_rank[0]
            return {
                "taxid": tid,
                "rank": rank,
                "name": sci_names.get(tid, f"taxid:{tid}"),
                "resolution_level": RANK_PRIORITY[rank],
                "lineage": {r: sci_names.get(lineages[0][r], f"taxid:{lineages[0][r]}")
                            for r in lineages[0]}}

    return {"taxid": None, "rank": "ambiguous", "name": "ambiguous", "resolution_level": 99, "lineage": {}}


def identify_samples(blast_hits: dict, read_to_sample: dict, parent: dict, ranks: dict, sci_names: dict, fragment_label: str) -> dict[str, dict]:
    """
    Groups blast hits by sample and runs lca to produce per-sample identifications.

    args:
        blast_hits: dict from parse_blast() mapping query ids to hit lists
        read_to_sample: dict from map_reads_to_samples() mapping query to sample id
        parent: dict mapping taxid to parent taxid
        ranks: dict mapping taxid to rank string
        sci_names: dict mapping taxid to scientific name
        fragment_label: string label for the fragment ('metazoan_313bp' or 'vertebrate_244bp')

    returns:
        dict mapping sample ids to identification result dicts
    """
    sample_hits:    dict = defaultdict(list)
    sample_queries: dict = defaultdict(list)

    for qid, hits in blast_hits.items():
        sample_id = read_to_sample.get(qid, qid)
        sample_hits[sample_id].extend(hits)
        sample_queries[sample_id].append(qid)

    results = {}
    for sample_id, hits in sample_hits.items():
        if not hits:
            continue
        pidents = [h["pident"] for h in hits]
        lca = lca_of_hits(hits, parent, ranks, sci_names)
        results[sample_id] = {
            "fragment":    fragment_label,
            "queries":     sample_queries[sample_id],
            "n_reads":     len(hits),
            "best_pident": max(pidents),
            "mean_pident": round(sum(pidents) / len(pidents), 2),
            **lca,
        }
    return results


# ── reconciliation ──────────────────────────────────────────────────────────

def reconcile(meta_ids: dict, vert_ids: dict, parent: dict, ranks: dict, sci_names: dict) -> dict[str, dict]:
    """
    Reconciles metazoan and vertebrate fragment identifications per sample. Selects the finest rank supported by both fragments. 
    If both agree at the same rank, that identification is kept. if they conflict at the same rank, falls back one rank coarser.
    If only one fragment has data, uses that result.

    args:
        meta_ids: dict of per-sample ids from the 313bp metazoan fragment
        vert_ids: dict of per-sample ids from the 244bp vertebrate fragment
        parent: dict mapping taxid to parent taxid
        ranks: dict mapping taxid to rank string
        sci_names: dict mapping taxid to scientific name

    returns:
        dict mapping sample ids to reconciled identification dicts
    """
    all_samples = set(meta_ids) | set(vert_ids)
    combined = {}

    for sid in sorted(all_samples):
        m = meta_ids.get(sid)
        v = vert_ids.get(sid)

        if m is None:
            entry = {"source": "vertebrate_only", **v}
        elif v is None:
            entry = {"source": "metazoan_only", **m}
        else:
            ml, vl = m["resolution_level"], v["resolution_level"]
            if ml == vl:
                if m["taxid"] == v["taxid"]:
                    entry = {"source": "both_agree", **m}
                else:
                    lin_taxids = get_lineage(m["taxid"], parent, ranks)
                    coarser = None
                    for rank in RANKS_OF_INTEREST[ml + 1:]:
                        if rank in lin_taxids:
                            tid = lin_taxids[rank]
                            coarser = {
                                "taxid": tid,
                                "rank": rank,
                                "name": sci_names.get(tid, f"taxid:{tid}"),
                                "resolution_level": RANK_PRIORITY[rank],
                                "lineage": m["lineage"],
                            }
                            break
                    entry = ({"source": "both_conflict_fallback", **coarser}
                             if coarser else
                             {"source": "both_conflict_ambiguous",
                              "taxid": None, "rank": "ambiguous",
                              "name": "ambiguous", "resolution_level": 99,
                              "lineage": {}})
            elif ml < vl:
                entry = {"source": "metazoan_finer", **m}
            else:
                entry = {"source": "vertebrate_finer", **v}

            entry["meta_best_pident"] = m["best_pident"]
            entry["meta_mean_pident"] = m["mean_pident"]
            entry["meta_n_reads"]     = m["n_reads"]
            entry["vert_best_pident"] = v["best_pident"]
            entry["vert_mean_pident"] = v["mean_pident"]
            entry["vert_n_reads"]     = v["n_reads"]

        combined[sid] = entry

    return combined


# Output functions

def label_fly_species(sample_id: str) -> str:
    """
    Returns the fly species label for a sample based on its two-letter prefix.

    args:
        sample_id: sample id string (e.g. 'CM_V01')

    returns:
        fly species label string from FLY_CODE, or unknown if prefix not found
    """
    return FLY_CODE.get(sample_id[:2].upper(),
                        f"unknown fly ({sample_id[:2].upper()})")


def _safe(d: dict, key: str, default: str = "") -> str:
    """
    Safely retrieves a value from a dict as a string, returning default if missing.

    args:
        d: dict to retrieve from
        key: key to look up
        default: value to return if key is missing or value is None

    returns:
        string value or default
    """
    val = d.get(key, default)
    return str(val) if val is not None else default


def write_single_fragment(ids: dict, outfile: str, fragment: str) -> None:
    """
    Writes per-sample identifications from a single fragment to a tsv file.

    args:
        ids: dict of per-sample identification results from identify_samples()
        outfile: path to write the output tsv
        fragment: fragment label string for the fragment column

    returns:
        none
    """
    with open(outfile, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow([
            "sample_id", "fly_species", "fragment",
            "identification", "rank", "resolution_level",
            "lineage_species", "lineage_genus", "lineage_family",
            "lineage_order", "lineage_class",
            "best_pident", "mean_pident", "n_reads", "ncbi_taxid",
        ])
        for sid in sorted(ids):
            rec = ids[sid]
            lin = rec.get("lineage", {})
            w.writerow([
                sid, label_fly_species(sid), fragment,
                rec.get("name", ""),   rec.get("rank", ""),
                rec.get("resolution_level", ""),
                lin.get("species", ""), lin.get("genus", ""),
                lin.get("family", ""),  lin.get("order", ""),
                lin.get("class", ""),
                rec.get("best_pident", ""), rec.get("mean_pident", ""),
                rec.get("n_reads", ""), _safe(rec, "taxid"),
            ])
    print(f"  written -> {outfile}")


def write_combined(combined: dict, meta_ids: dict, vert_ids: dict, outfile: str) -> None:
    """
    Writes the reconciled combined identification table to a tsv file.

    args:
        combined: dict of reconciled results from reconcile()
        meta_ids: dict of metazoan fragment results from identify_samples()
        vert_ids: dict of vertebrate fragment results from identify_samples()
        outfile: path to write the output tsv

    returns:
        none
    """
    with open(outfile, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["sample_id", "fly_species", "final_identification", "rank", "lineage_species", 
                    "lineage_genus", "lineage_family", "lineage_order", "lineage_class", "decision_source",
                    "meta_identification", "vert_identification", "meta_best_pident", "meta_mean_pident", "meta_n_reads",
                    "vert_best_pident", "vert_mean_pident", "vert_n_reads"])
        for sid in sorted(combined):
            rec = combined[sid]
            lin = rec.get("lineage", {})
            m   = meta_ids.get(sid, {})
            v   = vert_ids.get(sid, {})
            w.writerow([sid, label_fly_species(sid), rec.get("name", ""), rec.get("rank", ""),
                        lin.get("species", ""), lin.get("genus", ""), lin.get("family", ""),
                        lin.get("order", ""), lin.get("class", ""), rec.get("source", ""),
                        m.get("name", "N/A"), rec.get("meta_best_pident", m.get("best_pident", "N/A")),
                        rec.get("meta_mean_pident", m.get("mean_pident", "N/A")), rec.get("meta_n_reads", m.get("n_reads", "N/A")),
                        v.get("name", "N/A"), rec.get("vert_best_pident", v.get("best_pident", "N/A")),
                        rec.get("vert_mean_pident", v.get("mean_pident", "N/A")), rec.get("vert_n_reads", v.get("n_reads", "N/A")),
                        _safe(rec, "taxid"),
            ])
    print(f"  written -> {outfile}")