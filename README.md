# blowfly_diet_identification:

## Project Purpose

This project uses nanopore metabarcoding to characterize the diet composition of blow flies through gut-content and/or speck (reguritate + feces) analysis. Two COI amplicons minibarcodes are used:

- **Metazoan fragment (313 bp):** Broad detection of vertebrate taxa
- **Vertebrate fragment (244 bp):** Higher-resolution identification of vertebrate taxa

Consensus sequences are generated from Oxford Nanopore MinION reads using ONTbarcoder, then taxonomically identified using a custom BLAST-based pipeline (`blowfly_diet_id.py`). Results from both fragments are reconciled into a single diet profile per individual at the finest taxonomic rank supported by both datasets.

## Data Source

Raw nanopore sequencing data (`.fastq`) was generated from individual blow fly specimens using a dual-tagged amplicon pooling strategy. Two amplicon pools were sequenced:

- **Metazoan pool:** Amplified with the 313 bp COI primer set
- **Vertebrate pool:** Amplified with the 244 bp COI primer set

Raw `.fastq` files are not included in this repository due to file size. Data is available upon request.

## How the Sequences Were Generated

Sample preparation was based on the methods described in Srivathsan et al. (2021). Oxford Nanopore MinION sequencing was outsourced. Each individual fly sample was amplified using a sample-specific forward tag + universal COI primer combination, pooled by amplicon type (metazoan or vertebrate), and sequenced. Base-calling and demultiplexing were performed using ONTbarcoder v2.3 (conventional barcoding mode) with the .csv files following the required format (detailed in `data/demux/README.md`).

## Tools Used

| Tool | Version | Purpose | Link |
| --- | --- | --- | --- |
| ONTbarcoder | 2.3 | Consensus sequence generation from nanopore reads | https://github.com/asrivathsan/ONTbarcoder/releases/tag/2.3.0 |
| blowfly_diet_id.py | 0.1.0 | BLAST-based taxonomic identification and fragment reconciliation | `scripts/blowfly_diet_id.py` |
| summarise_diet.py | 0.1.0 | Simplifies pipeline output into a per-sample summary table | `scripts/summarise_diet.py` |
| build_seq2tax.py | 0.1.0 | Builds sequence ID → NCBI taxid mapping for local BLAST mode | `scripts/build_seq2tax.py` |
| NCBI BLAST+ | ≥2.12 | Local sequence similarity search (local mode only) | https://www.ncbi.nlm.nih.gov/books/NBK153387/ |
| Biopython | ≥1.81 | Remote BLAST queries and NCBI Entrez taxid resolution | https://biopython.org |
| openpyxl | ≥3.1 | Reading Excel demultiplexing files | https://openpyxl.readthedocs.io |

## Key Parameters and Choices

### ONTbarcoder (Conventional Barcoding Mode):

Parameters will vary based on minibarcodes used, but these parameters were used for preliminary gut-content samples.

- **Barcode length:** 313 bp (metazoan pool) or 244 bp (vertebrate pool)
- **Minimum read length:** 150 bp
- **Window to define product length:** 150 bp (barcode length ± 150)
- **Maximum deviation of read length from barcode length:** 100 bp
- **Mismatches for primer search:** 10
- **Tag mismatch:** 2
- **Genetic code:** 2 (vertebrate mitochondrial)
- Separate runs for metazoan and vertebrate amplicon pools

### blowfly_diet_id.py

- **`--min_identity`:** 97.0% (species-level threshold; lower to 93% for genus-level recovery)
- **`--min_aln_len`:** 200 bp
- **`--top_hits_pct`:** 1.0 (retain BLAST hits within 1% identity of the top hit before LCA)
- **`--blast_mode`:** `remote` for small datasets (queries NCBI directly); `local` for large datasets or HPC use
- Taxonomic resolution uses LCA (Lowest Common Ancestor) across top hits; results from both fragments are reconciled by selecting the finest rank both support

## How to Reproduce Results

### 1. Clone the repository

```
git clone https://github.com/Bailey-JJ/blowfly_diet_identification.git
cd blowfly_diet_identification
```

### 2. Install Python dependencies

```
pip install biopython openpyxl
```

### 3. Download ONTbarcoder

Download ONTbarcoder v2.3 for your OS from https://github.com/asrivathsan/ONTbarcoder/releases/tag/2.3.0 and place it in `programs/`. See `programs/README.md` for details.

### 4. Download NCBI taxonomy files

```
wget -P data/taxonomy/ https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
tar -xzf data/taxonomy/taxdump.tar.gz -C data/taxonomy/
```

Only `nodes.dmp` and `names.dmp` are needed.

### 5. Prepare raw reads

Place raw `.fastq.gz` files in `data/raw/` (see `data/raw/README.md`), then merge them:

```
bash scripts/merge_fastq.sh
```

### 6. Run ONTbarcoder

Open ONTbarcoder, select Conventional Barcoding mode, and run separately for each pool using the demultiplexing files in `data/demux/`. See `data/ontbarcoder_output/README.md` for where to direct the output. Copy the final `QC_compliant_barcodes_noamb_noerr.fa` files to `data/fasta/` as `meta_qc_compliant.fasta` and `vert_qc_compliant.fasta`.

### 7. Run the identification pipeline

To note: the --demux_file flag doesn't care which demultiplexing file is used as input since it is only pulling sample names, which should be the same across both demultiplexing files. If samples names are different use the specific demultiplexing file.

Example command:
```
python3 scripts/blowfly_diet_id.py --metazoan_fasta data/fasta/meta_qc_compliant.fasta --vertebrate_fasta data/fasta/vert_qc_compliant.fasta --demux_file data/demux/244bp_gut_demultiplexing_file.csv --tax_nodes data/taxonomy/nodes.dmp --tax_names data/taxonomy/names.dmp --blast_mode remote --output_prefix output/run1
```

### Local BLAST mode (large datasets / HPC)

First build local databases and a seq2tax mapping file (see `scripts/build_seq2tax.py`), then run:

```
python3 scripts/blowfly_diet_id.py --metazoan_fasta data/fasta/meta_qc_compliant.fasta --vertebrate_fasta data/fasta/vert_qc_compliant.fasta --demux_file data/demux/244bp_gut_demultiplexing_file.csv --tax_nodes data/taxonomy/nodes.dmp --tax_names data/taxonomy/names.dmp --blast_mode local --metazoan_db data/db/metazoan_COI --vertebrate_db data/db/vertebrate_COI --seq2tax data/db/seq2tax.tsv --output_prefix output/run1
```

### 8. Summarise results

```
python3 scripts/summarise_diet.py --run_prefix output/run1
```


## Project Structure

| Directory / File | Contents |
| --- | --- |
| `data/demux/` | Demultiplexing tables for ONTbarcoder (tag + primer combinations per sample) |
| `data/fasta/` | Merged fastq files and ONTbarcoder consensus FASTAs. Generated during pipeline, not tracked in git |
| `data/taxonomy/` | NCBI taxonomy files (`nodes.dmp`, `names.dmp`). Download separately, not tracked in git |
| `data/db/` | BLAST reference databases and `seq2tax.tsv`. Local mode only, not tracked in git |
| `data/ontbarcoder_output/` | ONTbarcoder output directories. Generated during pipeline, not tracked in git |
| `data/raw/` | Raw nanopore `.fastq.gz` files. Not tracked in git |
| `programs/` | ONTbarcoder application. Download separately, not tracked in git |
| `scripts/blowfly_diet_id.py` | Main taxonomic identification and fragment reconciliation pipeline |
| `scripts/diet_id_functions.py` | All functions used by blowfly_diet_id.py |
| `scripts/summarise_diet.py` | Simplifies pipeline output into a per-sample summary table |
| `scripts/build_seq2tax.py` | Helper script to build the seq_id --> taxid mapping file (local mode only) |
| `scripts/merge_fastq.sh` | Merges raw fastq.gz chunks into one fastq file per pool |
| `output/` | Per-run results. Generated during pipeline, not tracked in git |
| `README.md` | This file |

## Notes

- Re-running BLAST is slow in remote mode. The intermediate `*_blast.txt` files saved to `output/` can be reused on subsequent runs with `--metazoan_blast` / `--vertebrate_blast` to skip re-running BLAST.
- The `decision_source` column in `*_combined_ids.tsv` records how each identification was resolved (see `scripts/blowfly_diet_id.py` docstring for the full key).