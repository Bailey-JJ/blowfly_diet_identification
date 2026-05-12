# data/db/

Put local BLAST databases and the seq2tax mapping file here. Only needed if using local BLAST mode.

```
data/db/
├── metazoan_COI.* <-- local metazoan blast database files
├── vertebrate_COI.* <-- local vertebrate blast database files
└── seq2tax.tsv <-- sequence id to ncbi taxid mapping
```

See `scripts/build_seq2tax.py` for help building the seq2tax file.
