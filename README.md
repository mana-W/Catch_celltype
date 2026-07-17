# Catch cell type with Linnarsson adolescent mouse reference

This small script ranks possible cell type annotations for each Seurat cluster
using the Linnarsson lab adolescent mouse gene-search reference:
https://linnarssonlab.org/adolmouse/genesearch.html


## Input

The marker CSV must contain at least these two columns:

```text
cluster,gene
```

Important: gene order matters. Within each cluster, genes should already be
ordered by marker priority. The script reads from top to bottom.

## How query genes are chosen

For each cluster:

1. Start from the first marker gene.
2. Check whether the gene exists in the Linnarsson reference.
3. Keep recognized genes and skip unrecognized genes.
4. Stop when 10 recognized genes have been collected.

These 10 genes are reported in the `query_genes` column.

## Cache files

The script needs two files from the Linnarsson lab website:

- `genesearch.html`
- `exprstrings.js`


## Cache download

```bash
mkdir output/cache
curl -L https://linnarssonlab.org/adolmouse/genesearch.html  -o output/cache/genesearch.html
curl -L https://linnarssonlab.org/js/exprstrings.js -o output/cache/exprstrings.js
```

Then run:

```bash
python adolmouse_cluster_celltype_search.py
```

## Basic usage


```bash
python adolmouse_cluster_celltype_search.py \
  --markers markers.csv \
  --outdir output
```

## Output

The script writes two CSV files:

```text
cluster_best3_gene_celltypes.csv
cluster_celltype_rank_long.csv
```
