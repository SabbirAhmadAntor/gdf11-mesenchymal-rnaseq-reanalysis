#!/usr/bin/env Rscript
# GSE287646 diagnostics. Computes only. Writes no prose.

suppressPackageStartupMessages({
  library(DESeq2); library(GEOquery); library(org.Hs.eg.db)
  library(limma); library(msigdbr); library(ggplot2); library(dplyr)
})

setwd("/run/media/antor/MY FILES/Desktop/Research projects (own)/8. Stem cell project")
dir.create("output_v3/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("output_v3/figures", recursive = TRUE, showWarnings = FALSE)
RPT <- "output_v3/report.txt"
say <- function(...) { t <- paste0(...); cat(t, "\n"); cat(t, "\n", file = RPT, append = TRUE) }
cat("GSE287646 diagnostics\n", file = RPT)
say("Run date: ", as.character(Sys.time()))

counts <- read.table(gzfile("GSE287646_featureCounts_table.txt.gz"), header = TRUE,
                     row.names = 1, check.names = FALSE, sep = "\t")
meta <- pData(getGEO("GSE287646", GSEMatrix = TRUE)[[1]])
cd <- data.frame(row.names = gsub("Library name: ", "", meta$description),
                 GSM = rownames(meta),
                 Senescence = ifelse(grepl("mmc\\+", tolower(meta$title)), "Senescent", "Young"),
                 Treatment  = ifelse(grepl("gdf\\+", tolower(meta$title)), "GDF11", "Control"),
                 stringsAsFactors = FALSE)
cd <- cd[order(cd$GSM), ]
cd$Block <- factor(paste0("blk", ceiling(seq_len(nrow(cd)) / 4)))
common <- intersect(colnames(counts), rownames(cd))
stopifnot(length(common) == 16)
counts <- counts[, common]; cd <- cd[common, ]
cd$Senescence <- factor(cd$Senescence, levels = c("Young", "Senescent"))
cd$Treatment  <- factor(cd$Treatment,  levels = c("Control", "GDF11"))
counts <- counts[rowSums(counts >= 10) >= 4, ]
say("Genes analysed: ", nrow(counts))

vfit <- function(trt, blk = cd$Block, sen = cd$Senescence) {
  des <- model.matrix(~ blk + sen * trt)
  v <- voom(counts, des, lib.size = colSums(counts))
  f <- eBayes(lmFit(v, des))
  ci <- grep(":", colnames(des), value = TRUE)
  cs <- setdiff(grep("^sen", colnames(des), value = TRUE), ci)
  ct <- setdiff(grep("^trt", colnames(des), value = TRUE), ci)
  list(sen_ctrl = f$coefficients[, cs], gdf_young = f$coefficients[, ct],
       gdf_sen = f$coefficients[, ct] + f$coefficients[, ci], p_sen = f$p.value[, cs])
}

rev_stat <- function(fit, ntop = 3500) {
  S <- names(sort(fit$p_sen))[seq_len(ntop)]
  x <- fit$sen_ctrl[S]
  c(gdf_sen = cor(x, fit$gdf_sen[S]), gdf_young = cor(x, fit$gdf_young[S]),
    opp_sen = mean(sign(x) != sign(fit$gdf_sen[S])))
}

obs <- vfit(cd$Treatment); o <- rev_stat(obs)
say("\n=== 1. REVERSAL STATISTIC: OBSERVED vs EXACT PERMUTATION NULL ===")
say(sprintf("Observed (voom): r(sen,gdf_sen) = %.3f   r(sen,gdf_young) = %.3f   opposite-sign = %.3f",
            o["gdf_sen"], o["gdf_young"], o["opp_sen"]))

strata <- split(seq_len(16), paste(cd$Block, cd$Senescence))
say("Strata (expect 8 of size 2): ", length(strata), " | sizes ",
    paste(unique(lengths(strata)), collapse = ","))
patterns <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), length(strata))))
null_r <- numeric(nrow(patterns))
for (i in seq_len(nrow(patterns))) {
  tp <- as.character(cd$Treatment)
  for (k in seq_along(strata)) if (patterns[i, k]) tp[strata[[k]]] <- rev(tp[strata[[k]]])
  null_r[i] <- rev_stat(vfit(factor(tp, levels = c("Control", "GDF11"))))["gdf_sen"]
  if (i %% 32 == 0) cat("  permutation", i, "of", nrow(patterns), "\n")
}
say(sprintf("Permutation null: mean %.3f  sd %.3f  2.5%%..97.5%% = %.3f..%.3f",
            mean(null_r), sd(null_r), quantile(null_r, .025), quantile(null_r, .975)))
say(sprintf("One-sided p = %.4f  [n = %d permutations]", mean(null_r <= o["gdf_sen"]), length(null_r)))
write.csv(data.frame(perm_r = null_r), "output_v3/tables/permutation_null.csv", row.names = FALSE)
ggsave("output_v3/figures/Permutation_null.png",
       ggplot(data.frame(r = null_r), aes(r)) +
         geom_histogram(bins = 40, fill = "grey70", colour = "white") +
         geom_vline(xintercept = o["gdf_sen"], colour = "firebrick", linewidth = 1) +
         labs(x = "r(senescence LFC, GDF11-in-senescent LFC)", y = "permutations",
              subtitle = "red = observed") + theme_bw(), width = 5.5, height = 4, dpi = 300)

say("\n=== 2. CROSS-FITTED REVERSAL: signature and effect from DIFFERENT blocks ===")
half <- function(bl) {
  i <- cd$Block %in% bl
  des <- model.matrix(~ cd$Senescence[i] * cd$Treatment[i])
  v <- voom(counts[, i], des, lib.size = colSums(counts[, i]))
  f <- eBayes(lmFit(v, des))
  ci <- grep(":", colnames(des), value = TRUE)
  list(sen = f$coefficients[, 2], p = f$p.value[, 2],
       gdf_sen = f$coefficients[, 3] + f$coefficients[, ci])
}
splits <- list(c("blk1","blk2"), c("blk3","blk4"), c("blk1","blk3"),
               c("blk2","blk4"), c("blk1","blk4"), c("blk2","blk3"))
cf <- data.frame()
for (j in seq(1, 6, by = 2)) for (d in 0:1) {
  A <- half(splits[[j + d]]); B <- half(splits[[j + 1 - d]])
  S <- names(sort(A$p))[1:1000]
  cf <- rbind(cf, data.frame(discovery = paste(splits[[j + d]], collapse = "+"),
    estimation = paste(splits[[j + 1 - d]], collapse = "+"),
    r = cor(A$sen[S], B$gdf_sen[S]),
    opposite_sign = mean(sign(A$sen[S]) != sign(B$gdf_sen[S]))))
}
say(paste(capture.output(print(cf, row.names = FALSE, digits = 3)), collapse = "\n"))
say(sprintf("Mean cross-fitted r = %.3f (sd %.3f)", mean(cf$r), sd(cf$r)))
write.csv(cf, "output_v3/tables/crossfit_reversal.csv", row.names = FALSE)

say("\n=== 3. MINIMUM DETECTABLE EFFECT SIZE, GDF11 in senescent MSCs ===")
dds <- DESeq(DESeqDataSetFromMatrix(counts, cd, ~ Block + Senescence + Treatment + Senescence:Treatment))
IX <- "SenescenceSenescent.TreatmentGDF11"
r_gs <- results(dds, contrast = list(c("Treatment_GDF11_vs_Control", IX)))
se <- r_gs$lfcSE[!is.na(r_gs$lfcSE)]
mde <- function(a) (qnorm(1 - a / 2) + qnorm(0.80)) * se
for (a in c(0.05, 0.05 / nrow(counts)))
  say(sprintf("alpha = %-10.3g median MDE = %.2f log2FC (%.2f-fold)  80%% of genes below %.2f",
              a, median(mde(a)), 2^median(mde(a)), quantile(mde(a), 0.8)))
expr <- cut(r_gs$baseMean[!is.na(r_gs$lfcSE)],
            quantile(r_gs$baseMean[!is.na(r_gs$lfcSE)], 0:4/4), include.lowest = TRUE,
            labels = c("Q1 low","Q2","Q3","Q4 high"))
say("\nMDE by expression quartile (alpha = 0.05):")
say(paste(capture.output(round(tapply(mde(0.05), expr, median), 2)), collapse = "\n"))

say("\n=== 4. SENESCENCE SCORING AGAINST PUBLISHED GENE SETS ===")
cgp <- tryCatch(msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CGP"),
                error = function(e) msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CGP"))
want <- c("SAUL_SEN_MAYO", "FRIDMAN_SENESCENCE_UP", "FRIDMAN_SENESCENCE_DN")
vsd <- assay(vst(dds, blind = FALSE))
rownames(vsd) <- mapIds(org.Hs.eg.db, sub("\\..*$", "", rownames(vsd)),
                        column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
vsd <- vsd[!is.na(rownames(vsd)) & !duplicated(rownames(vsd)), ]
z <- t(scale(t(vsd))); scores <- list()
for (w in want) {
  g <- intersect(unique(cgp$gene_symbol[cgp$gs_name == w]), rownames(z))
  if (length(g) < 10) { say(w, ": only ", length(g), " genes matched, skipped"); next }
  scores[[w]] <- colMeans(z[g, , drop = FALSE])
  say(sprintf("%-24s %3d genes matched", w, length(g)))
}
if (length(scores)) {
  sc <- as.data.frame(scores); sc$Senescence <- cd$Senescence; sc$Treatment <- cd$Treatment
  say("\nMean score by group:")
  say(paste(capture.output(round(aggregate(sc[names(scores)],
      list(Group = paste(sc$Senescence, sc$Treatment)), mean), 3)), collapse = "\n"))
  for (w in names(scores)) {
    tt <- t.test(scores[[w]] ~ cd$Senescence)
    say(sprintf("%-24s senescent vs young: t = %6.2f, p = %.3g", w, tt$statistic, tt$p.value))
  }
  write.csv(sc, "output_v3/tables/senescence_scores.csv")
  long <- do.call(rbind, lapply(names(scores), function(w)
    data.frame(set = w, score = scores[[w]], Senescence = cd$Senescence, Treatment = cd$Treatment)))
  ggsave("output_v3/figures/Senescence_scores.png",
         ggplot(long, aes(interaction(Senescence, Treatment), score, fill = Senescence)) +
           geom_boxplot(outlier.shape = NA) + geom_jitter(width = .15, size = 1.5) +
           facet_wrap(~set, scales = "free_y") + theme_bw() +
           theme(axis.text.x = element_text(angle = 30, hjust = 1)) + labs(x = NULL),
         width = 9, height = 3.6, dpi = 300)
}

say("\n=== 5. GSEA ASYMMETRY DIAGNOSTIC, young arm vs senescent arm ===")
r_gy <- results(dds, name = "Treatment_GDF11_vs_Control")
for (nm in c("gdf_young", "gdf_sen")) {
  r <- if (nm == "gdf_young") r_gy else r_gs
  say(sprintf("%-10s frac p<0.05 = %.4f (null 0.05)   sd(stat) = %.3f   median|LFC| = %.3f",
              nm, mean(r$pvalue < 0.05, na.rm = TRUE), sd(r$stat, na.rm = TRUE),
              median(abs(r$log2FoldChange), na.rm = TRUE)))
}
png("output_v3/figures/pvalue_histograms.png", 900, 400, res = 110)
par(mfrow = c(1, 2))
hist(r_gy$pvalue, breaks = 50, main = "GDF11 in young", xlab = "p")
hist(r_gs$pvalue, breaks = 50, main = "GDF11 in senescent", xlab = "p")
dev.off()

say("\nDone. Read output_v3/report.txt.")
