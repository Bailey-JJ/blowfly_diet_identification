# data/taxonomy/

Put NCBI taxonomy files here. Download and extract with the following commands, or find and download the most updated version:

```bash
wget -P data/taxonomy/ https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
tar -xzf data/taxonomy/taxdump.tar.gz -C data/taxonomy/
```

Only `nodes.dmp` and `names.dmp` are required by the pipeline.
