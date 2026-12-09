#!/usr/bin/env bash
set -e

echo "=== Step 1/4: Downloading GSE63577 count matrix and metadata from NCBI GEO ==="
python3 scripts/01_download.py

echo "=== Step 2/4: Running multi-factor DESeq2 differential expression (~ cell_line + condition) ==="
Rscript scripts/02_deseq2.R

echo "=== Step 3/4: Running Gene Ontology (Biological Process) enrichment analysis ==="
Rscript scripts/03_enrichment.R

echo "=== Step 4/4: Generating Display Item of Merit (Figure 1) and Co-Regulation Matrix (Figure 2) ==="
python3 scripts/04_plots.py

echo "=== Pipeline complete! All results saved to results/ and figures/ ==="
