# data/raw/

Place raw nanopore sequencing output here (.fastq.gz files), organized into one subdirectory per pool:

```
data/raw/
├── 7473_001/       ← metazoan pool (313 bp)
└── 7473_002/       ← vertebrate pool (244 bp)
```

Run `bash scripts/merge_fastq.sh` from the project root to merge the samples into single .fastq files in `data/fasta/`.
