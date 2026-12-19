#!/usr/bin/env Rscript
# GSE287646 re-analysis, corrected design.
# Computes only. Writes tables and a plain-text report. Writes no prose.

suppressPackageStartupMessages({
  library(DESeq2); library(GEOquery); library(org.Hs.eg.db)
  library(clusterProfiler); library(msigdbr); library(ggplot2); library(dplyr)
})

setwd("/run/media/antor/MY FILES/Desktop/Research projects (own)/8. Stem cell project")
dir.create("output_v2/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("output_v2/figures", recursive = TRUE, showWarnings = FALSE)
RPT <- "output_v2/report.txt"
say <- function(...) { txt <- paste0(...); cat(txt, "\n"); cat(txt, "\n", file = RPT, append = TRUE) }
cat("GSE287646 re-analysis\n", file = RPT)
say("Run date: ", as.character(Sys.time()))

# ---------------------------------------------------------------- 1. LOAD
cfile <- "GSE287646_featureCounts_table.txt.gz"
say("Counts file md5: ", tools::md5sum(cfile))
counts <- read.table(gzfile(cfile), header = TRUE, row.names = 1,
                     check.names = FALSE, sep = "\t")
say("Counts matrix: ", nrow(counts), " genes x ", ncol(counts), " samples")

gse <- getGEO("GSE287646", GSEMatrix = TRUE)
meta <- pData(gse[[1]])
libname <- gsub("Library name: ", "", meta$description)

sen <- ifelse(grepl("mmc\\+", tolower(meta$title)), "Senescent", "Young")
trt <- ifelse(grepl("gdf\\+", tolower(meta$title)), "GDF11", "Control")

cd <- data.frame(row.names = libname, GSM = rownames(meta),
                 Senescence = sen, Treatment = trt, stringsAsFactors = FALSE)

# ------------------------------------------------- 2. BLOCK, FROM GSM ORDER
cd <- cd[order(cd$GSM), ]
cd$Block <- factor(paste0("blk", ceiling(seq_len(nrow(cd)) / 4)))
tab <- table(cd$Block, paste(cd$Senescence, cd$Treatment))
say("\n--- Block x group design table ---"); say(paste(capture.output(tab), collapse = "\n"))
if (!all(tab == 1)) stop("STOP: blocks are not balanced 1-per-group. Inspect before continuing.")

common <- intersect(colnames(counts), rownames(cd))
if (length(common) != 16) stop("STOP: expected 16 matched samples, got ", length(common))
counts <- counts[, common]; cd <- cd[common, ]
cd$Senescence <- factor(cd$Senescence, levels = c("Young", "Senescent"))
cd$Treatment  <- factor(cd$Treatment,  levels = c("Control", "GDF11"))

# ------------------------------------- 3. GATE A: verify the senescence model
mk <- c(CDKN1A = "ENSG00000124762", CDKN2A = "ENSG00000147889",
        LMNB1  = "ENSG00000113368", MKI67  = "ENSG00000148773",
        IL6    = "ENSG00000136244", CXCL8  = "ENSG00000169429",
        MMP3   = "ENSG00000149968", SERPINE1 = "ENSG00000106366")
cpm <- t(t(counts) / colSums(counts)) * 1e6
rownames(cpm) <- sub("\\..*$", "", rownames(cpm))
gmean <- sapply(names(mk), function(g)
  if (mk[g] %in% rownames(cpm)) tapply(cpm[mk[g], ], cd$Senescence, mean) else c(NA, NA))
say("\n--- GATE A: senescence markers, CPM by state ---")
say(paste(capture.output(round(t(gmean), 1)), collapse = "\n"))

p21 <- cpm["ENSG00000124762", ]
if (mean(p21[cd$Senescence == "Senescent"]) < 3 * mean(p21[cd$Senescence == "Young"]))
  stop("STOP: CDKN1A does not separate the groups as labelled. Mapping is wrong.")
say("Gate A passed: CDKN1A separation confirms the group labels independently.")

say("\n--- Senescent arm only, SASP by block (CPM) ---")
sn <- cd$Senescence == "Senescent"
sasp <- sapply(c("IL6", "CXCL8", "MMP3"), function(g)
  tapply(cpm[mk[g], sn], droplevels(cd$Block[sn]), mean))
say(paste(capture.output(round(sasp, 1)), collapse = "\n"))

# ----------------------------------------------------- 4. DESEQ2, TWO MODELS
keep_fn <- function(m) rowSums(m >= 10) >= 4
fit <- function(design_formula) {
  d <- DESeqDataSetFromMatrix(counts, cd, design = design_formula)
  d <- d[keep_fn(counts(d)), ]
  DESeq(d)
}
dds_nb <- fit(~ Senescence + Treatment + Senescence:Treatment)
dds    <- fit(~ Block + Senescence + Treatment + Senescence:Treatment)
say("\nGenes retained after filtering: ", nrow(dds))

n_sig <- function(r) sum(!is.na(r$padj) & r$padj < 0.05)
IX <- "SenescenceSenescent.TreatmentGDF11"
terms_nb <- list(Senescence = "Senescence_Senescent_vs_Young",
                 GDF11_in_Young = "Treatment_GDF11_vs_Control", Interaction = IX)
say("\n--- DEG counts at padj<0.05, unblocked vs blocked ---")
for (nm in names(terms_nb))
  say(sprintf("%-16s unblocked %6d   blocked %6d", nm,
              n_sig(results(dds_nb, name = terms_nb[[nm]])),
              n_sig(results(dds,    name = terms_nb[[nm]]))))

res <- list(
  sen_ctrl  = results(dds, name = "Senescence_Senescent_vs_Young"),
  sen_gdf   = results(dds, contrast = list(c("Senescence_Senescent_vs_Young", IX))),
  gdf_young = results(dds, name = "Treatment_GDF11_vs_Control"),
  gdf_sen   = results(dds, contrast = list(c("Treatment_GDF11_vs_Control", IX))),
  inter     = results(dds, name = IX))
say("\n--- All five contrasts, blocked model, padj<0.05 ---")
for (nm in names(res)) say(sprintf("%-10s %6d", nm, n_sig(res[[nm]])))

sym <- mapIds(org.Hs.eg.db, keys = sub("\\..*$", "", rownames(dds)),
              column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
add_sym <- function(r) { d <- as.data.frame(r); d$SYMBOL <- sym; d }
for (nm in names(res))
  write.csv(add_sym(res[[nm]]), paste0("output_v2/tables/DE_", nm, ".csv"))

# ------------------------------------------------------------ 5. QC FIGURES
vsd <- vst(dds, blind = FALSE)
pc <- plotPCA(vsd, intgroup = c("Senescence", "Treatment", "Block"), returnData = TRUE)
pv <- round(100 * attr(pc, "percentVar"))
for (v in c("Senescence", "Treatment", "Block")) {
  ggsave(paste0("output_v2/figures/PCA_by_", v, ".png"),
         ggplot(pc, aes(PC1, PC2, colour = .data[[v]])) + geom_point(size = 4) +
           labs(x = paste0("PC1: ", pv[1], "%"), y = paste0("PC2: ", pv[2], "%")) +
           theme_bw(), width = 5.5, height = 4.5, dpi = 300)
}

# ------------------------------------------- 6. GATE B: is there a GDF11 effect
say("\n--- GATE B: GDF11 effect size ---")
for (nm in c("gdf_young", "gdf_sen")) {
  r <- res[[nm]]
  say(sprintf("%-10s padj<0.05: %d   nominal p<0.05 & |LFC|>1: %d", nm, n_sig(r),
              sum(!is.na(r$pvalue) & r$pvalue < 0.05 & abs(r$log2FoldChange) > 1)))
}
say("If both rows are ~0, the reversal analysis has nothing to measure. Read before proceeding.")

# --------------------------------------------------- 7. REVERSAL ANALYSIS
S <- rownames(res$sen_ctrl)[!is.na(res$sen_ctrl$padj) & res$sen_ctrl$padj < 0.05 &
                              abs(res$sen_ctrl$log2FoldChange) > 1]
say("\n--- Reversal analysis, senescence signature n = ", length(S), " genes ---")
if (length(S) >= 50) {
  for (arm in c("gdf_sen", "gdf_young")) {
    x <- res$sen_ctrl[S, "log2FoldChange"]; y <- res[[arm]][S, "log2FoldChange"]
    say(sprintf("%-10s opposite-sign fraction %.3f   Pearson r %.3f   Spearman %.3f",
                arm, mean(sign(x) != sign(y), na.rm = TRUE),
                cor(x, y, use = "complete.obs"),
                cor(x, y, method = "spearman", use = "complete.obs")))
  }
  dfp <- data.frame(sen = res$sen_ctrl[S, "log2FoldChange"],
                    gdf = res$gdf_sen[S, "log2FoldChange"])
  ggsave("output_v2/figures/Reversal_scatter.png",
         ggplot(dfp, aes(sen, gdf)) + geom_point(alpha = .3, size = 1) +
           geom_hline(yintercept = 0) + geom_vline(xintercept = 0) +
           geom_smooth(method = "lm", se = FALSE) +
           labs(x = "log2FC senescence (control arm)",
                y = "log2FC GDF11 (senescent arm)") + theme_bw(),
         width = 5, height = 5, dpi = 300)
  write.csv(data.frame(gene = S, symbol = sym[S],
                       lfc_senescence = res$sen_ctrl[S, "log2FoldChange"],
                       lfc_gdf11_in_senescent = res$gdf_sen[S, "log2FoldChange"]),
            "output_v2/tables/Reversal_signature.csv", row.names = FALSE)
} else say("Signature too small for a stable reversal estimate. Reporting skipped.")

# ------------------------------------------------------------------ 8. GSEA
hm <- tryCatch(msigdbr(species = "Homo sapiens", collection = "H"),
               error = function(e) msigdbr(species = "Homo sapiens", category = "H"))
t2g <- dplyr::select(hm, gs_name, gene_symbol)
set.seed(42)
for (nm in names(res)) {
  d <- add_sym(res[[nm]]); d <- d[!is.na(d$SYMBOL) & !is.na(d$stat), ]
  d <- d[!duplicated(d$SYMBOL), ]
  rk <- sort(setNames(d$stat, d$SYMBOL), decreasing = TRUE)
  g <- GSEA(rk, TERM2GENE = t2g, pvalueCutoff = 0.05, eps = 0, seed = TRUE)
  write.csv(as.data.frame(g), paste0("output_v2/tables/GSEA_", nm, ".csv"), row.names = FALSE)
  say(sprintf("GSEA %-10s significant Hallmark sets: %d", nm, nrow(as.data.frame(g))))
}

say("\nDone. Read output_v2/report.txt before writing anything.")
