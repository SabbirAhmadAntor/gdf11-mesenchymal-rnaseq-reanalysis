#!/usr/bin/env bash
# Runs the five scripts in order from the top folder of this deposit.
set -e
cd "$(dirname "$0")/.."
test -f data/GSE287646_featureCounts_table.txt.gz || { echo "Put GSE287646_featureCounts_table.txt.gz from GEO into data/ first."; exit 1; }
mkdir -p results figures
Rscript code/01_model_and_checks.R 2>&1 | tee results/01_model_and_checks_log.txt
Rscript code/02_gene_sets_and_pathway.R 2>&1 | tee results/02_gene_sets_and_pathway_log.txt
Rscript code/03_figures.R 2>&1 | tee results/03_figures_log.txt
Rscript code/04_mhc_region_check.R 2>&1 | tee results/04_mhc_region_check_log.txt
Rscript code/05_reversal_permutation.R 2>&1 | tee results/05_reversal_permutation_log.txt
