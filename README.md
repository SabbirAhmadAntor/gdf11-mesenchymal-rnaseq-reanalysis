# GDF11 elicits a negligible transcriptional response in an immortalized human mesenchymal stem cell model

This repository holds the analysis code, output tables and figures for the paper above. It is a mirror of the Zenodo deposit "Code and results for "GDF11 Elicits a Negligible Transcriptional Response in an Immortalized Human Mesenchymal Stem Cell Model" (re-analysis of GEO GSE287646)", version 1.1.0.

## Summary

The study re-analyzes 16 public RNA-seq libraries from GEO series GSE287646, asking whether GDF11 treatment changes gene expression in ASC52telo mesenchymal stem cells.

- **Design:** mitomycin C-induced senescence crossed with GDF11 treatment, with four replicates per group. No new data were generated.
- **Gene-level analysis:** DESeq2 models with and without the replicate block, leave-one-block-out refits, equivalence tests and post hoc sensitivity bounds.
- **Gene sets and pathways:** senescence gene-set scoring and checks of the GDF11 signaling pathway.
- **Permutation checks:** two permutation analyses, a read-depth check of the MHC region, and the scripts that draw the published figures.

## Paper and archived version

- Paper: presented at the 2026 International Conference on Recent Progresses in Science, Engineering and Technology (ICRPSET). The paper has no DOI yet.
- Zenodo: https://doi.org/10.5281/zenodo.24271893

The Zenodo deposit is the archived version of record. This GitHub repository mirrors it for browsing.

## What is in this repository

| Path | What it is |
|---|---|
| `code/01_model_and_checks.R` | DESeq2 models with and without the replicate block, the twofold-threshold test, leave-one-block-out refits, equivalence tests (TOST), post hoc sensitivity bounds, VARS1 diagnostics |
| `code/02_gene_sets_and_pathway.R` | Senescence markers, gene-set scores, GDF11 pathway expression, SMAD targets, follistatin, aminoacyl-tRNA synthetases |
| `code/03_figures.R` | Figures 1 to 4 at print size, 600 dpi |
| `code/04_mhc_region_check.R` | Check of read counts in the MHC region around VARS1 |
| `code/05_reversal_permutation.R` | Reversal statistic, its exact permutation null over all 256 labelings, and the cross-fitted estimate |
| `code/run_all.sh` | Runs the five scripts in order |
| `gene_sets/senescence_gene_sets.tsv` | The three gene sets used for scoring |
| `results/` | Logs of the five scripts, `de_results_blocked_model.csv` (all 19,525 genes, four contrasts, equivalence p-values), `senescence_scores.csv` and `reversal_permutation_null.csv` |
| `figures/` | The four figures as published |
| `original_analysis/` | Scripts and output tables from the original analysis sessions, kept as run |
| `data/README.txt` | Where to put the count matrix (see Data availability) |
| `ZENODO_README.md` | The deposit's original README, unchanged |

`ZENODO_README.md` maps each table, figure and section of the paper to the log or script it comes from. It also includes the analysis notes.

## How to run

Requirements: R 4.3 with DESeq2 1.42.0, limma, org.Hs.eg.db, ggplot2 and gridExtra. No internet access is needed.

1. Download `GSE287646_featureCounts_table.txt.gz` from GEO series [GSE287646](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE287646) and place it in `data/`.
2. From the top folder of the repository, run:

   ```bash
   bash code/run_all.sh
   ```

This runs the five scripts in order and rewrites `results/` and `figures/`. It takes about fifteen minutes; the permutation step in script 05 takes most of that.

Three analyses in the paper come only from the scripts in `original_analysis/`:

- the 40 balanced random block assignments under limma-voom;
- the gene-permutation GSEA with 64 randomized labelings;
- the CAMERA competitive tests.

These scripts have different requirements from the main pipeline:

- They read the sample titles from GEO with GEOquery, so they need internet access.
- They need clusterProfiler, msigdbr, limma and edgeR.
- They contain the folder paths of the machine they were run on. Edit the `setwd()` line at the top of each script before rerunning.

## Data availability

The count matrix is not redistributed here. It is the supplementary file `GSE287646_featureCounts_table.txt.gz` of GEO series [GSE287646](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE287646).

Sample labels are taken from the column order of that matrix, which follows GSM8749322 to GSM8749337: replicates rep1 to rep4, and within each replicate MMC-/GDF-, MMC-/GDF+, MMC+/GDF-, MMC+/GDF+.

The gene sets `SAUL_SEN_MAYO`, `FRIDMAN_SENESCENCE_UP` and `FRIDMAN_SENESCENCE_DN` are taken from the Molecular Signatures Database (MSigDB, collection C2:CGP, release 2026.1.Hs), which distributes its gene sets under CC BY 4.0.

All output tables, logs and figures are included here and in the Zenodo deposit.

## License

Code is released under the MIT License (see `LICENSE`). Tables, logs and figures are released under CC BY 4.0.

## Note on tools

The analysis code was written with the assistance of a generative AI system (Claude, Anthropic). The authors reviewed the code and its output and take responsibility for both.

## How to cite

Please cite the paper:

> Antor, S. A., Mahmud, M. A., Soash, M. A. S., Bakul, M. M. H., Arpa, N. K., & Biswas, G. C. (2026). GDF11 elicits a negligible transcriptional response in an immortalized human mesenchymal stem cell model. Accepted after peer review and presented at the 2026 International Conference on Recent Progresses in Science, Engineering and Technology (ICRPSET), University of Rajshahi, Bangladesh, December 8-9, 2026.

and the code and results:

> Antor, S. A., Mahmud, M. A., Soash, M. A. S., Bakul, M. M. H., Arpa, N. K., & Biswas, G. C. (2026). Code and results for "GDF11 Elicits a Negligible Transcriptional Response in an Immortalized Human Mesenchymal Stem Cell Model" (re-analysis of GEO GSE287646) (Version 1.1.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.24271893
