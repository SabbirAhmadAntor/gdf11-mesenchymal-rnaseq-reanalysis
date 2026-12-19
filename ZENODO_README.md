# Code and results: re-analysis of GEO series GSE287646 (GDF11 in senescent mesenchymal stem cells)

This deposit holds the analysis code, output tables and figures for the paper

> S. A. Antor, M. Al-Mahmud, M. A. S. Soash, M. M. H. Bakul, N. K. Arpa, and G. C. Biswas,
> "GDF11 Elicits a Negligible Transcriptional Response in an Immortalized Human Mesenchymal Stem Cell Model,"
> 2026 International Conference on Recent Progresses in Science, Engineering and Technology (ICRPSET), 2026.

The study re-analyzes 16 public RNA-seq libraries (ASC52telo cells; mitomycin C-induced senescence crossed with
GDF11 treatment; four replicates per group). No new data were generated.

## Data

The count matrix is not redistributed here. Download `GSE287646_featureCounts_table.txt.gz` from GEO series
[GSE287646](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE287646) and place it in `data/`.

Sample labels are taken from the column order of that matrix, which follows GSM8749322 to GSM8749337:
replicates rep1 to rep4, and within each replicate MMC-/GDF-, MMC-/GDF+, MMC+/GDF-, MMC+/GDF+.
This order was checked against the GEO sample titles.

## How to run

Requirements: R 4.3 with DESeq2 1.42.0, limma, org.Hs.eg.db, ggplot2 and gridExtra. No internet access is needed.

```bash
bash code/run_all.sh
```

This runs the five scripts in order and rewrites `results/` and `figures/`. It takes about fifteen minutes; the
permutation step in script 05 takes most of that.

## Contents

| Path | What it is |
|---|---|
| `code/01_model_and_checks.R` | DESeq2 models with and without the replicate block, the twofold-threshold test, leave-one-block-out refits, equivalence tests (TOST), post hoc sensitivity bounds, VARS1 diagnostics |
| `code/02_gene_sets_and_pathway.R` | Senescence markers, gene-set scores, GDF11 pathway expression, SMAD targets, follistatin, aminoacyl-tRNA synthetases |
| `code/03_figures.R` | Figures 1 to 4 at print size, 600 dpi |
| `code/04_mhc_region_check.R` | Check of read counts in the MHC region around VARS1 |
| `code/05_reversal_permutation.R` | Reversal statistic, its exact permutation null over all 256 labelings, and the cross-fitted estimate |
| `gene_sets/senescence_gene_sets.tsv` | The three gene sets used for scoring |
| `results/` | Logs of the five scripts, `de_results_blocked_model.csv` (all 19,525 genes, four contrasts, equivalence p-values), `senescence_scores.csv` and `reversal_permutation_null.csv` (the statistic under each of the 256 labelings) |
| `figures/` | The four figures as published |
| `original_analysis/` | Scripts and output tables from the original analysis sessions, kept as run (see below) |

## Where each result in the paper comes from

| Paper item | Source |
|---|---|
| Table I, genes at a twofold threshold | `results/01_model_and_checks_log.txt`, section 1 |
| Block exclusion (Section III-B, Table II) | same log, section 2 |
| Equivalence tests (Table II) | same log, section 3 |
| Sensitivity bounds (Table II, Fig. 3B) | same log, section 4 |
| VARS1 counts, Cook's distance, neighboring loci | same log, section 5 |
| Read loss in the MHC region around VARS1 (Section III-C) | `results/04_mhc_region_check_log.txt` |
| Marker CPM values, block 1 secretory output | `results/02_gene_sets_and_pathway_log.txt`, section 1 |
| Gene-set scores (Section III-A, Fig. 2) | same log, section 2 |
| Table III and follistatin | same log, section 3 |
| SMAD targets | same log, section 4 |
| Synthetases, ATF4 targets, VARS2 | same log, section 5 |
| Figures 1 to 4 | `code/03_figures.R` |
| Reversal statistic, permutation null and p-value, Table IV, cross-fitted estimate (Section III-E) | `results/05_reversal_permutation_log.txt` |
| 40 random block assignments (limma-voom), gene-permutation GSEA with 64 relabelings, CAMERA | `original_analysis/` |

## The `original_analysis` folder

These are the scripts and tables from the original analysis sessions, unchanged. Three analyses in the paper come
only from them: the 40 balanced random block assignments under limma-voom, the gene-permutation GSEA with 64
randomized labelings, and the CAMERA competitive tests. The reversal analysis was first run there
(`run_diagnostics_v3.R`, `permutation_null.csv`, `crossfit_reversal.csv`); `code/05` repeats it with the same
functions and gives the same numbers. Several of the other scripts there are earlier versions of checks that
`code/01` and `code/02` now reproduce in one place.

These scripts read the sample titles from GEO with GEOquery, need clusterProfiler, msigdbr, limma and edgeR, and
contain the folder paths of the machine they were run on. Edit the `setwd()` line at the top before rerunning.
`MANIFEST.txt` in that folder lists the files.

## Analysis notes

- Genes with at least 10 counts in at least 4 samples were kept (19,525). These include ten pseudoautosomal Y
  annotations, kept as separate entries.
- Model: `~ Block + Senescence * Treatment`, Benjamini-Hochberg FDR 0.05.
- Equivalence tests use the DESeq2 `lessAbs` alternative with default independent filtering. Genes removed by the
  filter are counted as not equivalent.
- Gene-set scores are means of row-standardized variance-stabilized expression. Group means in the log are over
  all eight samples of each senescence state.
- The reversal statistic is the Pearson correlation, over the 3,500 genes with the smallest senescence p-values,
  between the senescence effect in untreated cells and the GDF11 effect in senescent cells (limma-voom). Under
  each of the 256 within-stratum labelings the model is refitted and the gene selection and both effects are
  recomputed, so the permutation p-value is valid under the null of no treatment effect.
- Counts for genes in the MHC region (6p21.3) and in 17q21.31 are close to zero for conserved constitutive genes
  such as RPS18, TUBB, KANSL1 and NSF, while the polymorphic HLA class I genes keep their reads. This is the
  pattern expected when reads that also match alternate haplotype sequences of GRCh38 are discarded as
  multi-mapping. Counts in these regions, including VARS1, should not be read as expression levels.

## Gene sets

`SAUL_SEN_MAYO`, `FRIDMAN_SENESCENCE_UP` and `FRIDMAN_SENESCENCE_DN` are taken from the Molecular Signatures
Database (MSigDB, collection C2:CGP, release 2026.1.Hs), which distributes its gene sets under CC BY 4.0. The
original sources are Saul et al., Nat. Commun. 13:4827 (2022), and Fridman and Tainsky, Oncogene 27:5975 (2008).

## Version history

- 1.1.0: added `code/04_mhc_region_check.R` and `code/05_reversal_permutation.R` with their logs and
  `results/reversal_permutation_null.csv`; updated `README.md` and `code/run_all.sh`. No other file changed.
- 1.0.0: first release.

## License

Code is released under the MIT License (see `LICENSE`). Tables, logs and figures are released under CC BY 4.0.

## Note on tools

The analysis code was written with the assistance of a generative AI system (Claude, Anthropic). The authors
reviewed the code and its output and take responsibility for both.
