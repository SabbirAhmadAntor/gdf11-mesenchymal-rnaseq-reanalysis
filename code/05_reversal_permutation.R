# 05_reversal_permutation.R
# The reversal statistic of Section III-E, its exact permutation null (all 256 within-stratum labelings)
# and the cross-fitted estimate. The functions are those of the original analysis
# (original_analysis/scripts/run_diagnostics_v3.R), with the sample table built from the column order.
# Run from the top folder (about 5 to 10 minutes):
#   Rscript code/05_reversal_permutation.R 2>&1 | tee results/05_reversal_permutation_log.txt
suppressPackageStartupMessages(library(limma))
DATA <- "data/GSE287646_featureCounts_table.txt.gz"
dir.create("results", showWarnings=FALSE)
raw <- read.table(gzfile(DATA), header=TRUE, row.names=1, check.names=FALSE, sep="\t")
stopifnot(ncol(raw) == 16)
cd <- data.frame(row.names=colnames(raw),
  Senescence=factor(rep(c("Young","Young","Senescent","Senescent"),4), levels=c("Young","Senescent")),
  Treatment=factor(rep(c("Control","GDF11"),8), levels=c("Control","GDF11")),
  Block=factor(paste0("blk",rep(1:4,each=4))))
say <- function(...) cat(sprintf(...),"\n")
counts <- raw[rowSums(raw>=10)>=4,]
say("genes analysed: %d", nrow(counts))

# One limma-voom fit for a given set of treatment labels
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
# Reversal statistic: Pearson correlation, over the 3,500 genes with the smallest senescence p-values in THIS fit,
# between the senescence effect in untreated cells and the GDF11 effect in senescent cells
rev_stat <- function(fit, ntop = 3500) {
  S <- names(sort(fit$p_sen))[seq_len(ntop)]
  x <- fit$sen_ctrl[S]
  c(gdf_sen = cor(x, fit$gdf_sen[S]), gdf_young = cor(x, fit$gdf_young[S]), opp_sen = mean(sign(x) != sign(fit$gdf_sen[S])))
}

say("\n=== 1. Observed statistic ===")
o <- rev_stat(vfit(cd$Treatment))
say("r(senescence, GDF11 in senescent) = %.3f | r(senescence, GDF11 in proliferating) = %.3f | opposite-sign share = %.3f", o[1], o[2], o[3])

say("\n=== 2. Exact permutation null: all 256 within-stratum labelings, everything recomputed under each ===")
strata <- split(seq_len(16), paste(cd$Block, cd$Senescence))
say("strata: %d, each of size %s", length(strata), paste(unique(lengths(strata)), collapse=","))
patterns <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), length(strata))))     # row 1 is the real labeling
null_r <- numeric(nrow(patterns))
for (i in seq_len(nrow(patterns))) {
  tp <- as.character(cd$Treatment)
  for (k in seq_along(strata)) if (patterns[i, k]) tp[strata[[k]]] <- rev(tp[strata[[k]]])
  null_r[i] <- rev_stat(vfit(factor(tp, levels = c("Control", "GDF11"))))["gdf_sen"]
}
swaps <- rowSums(patterns)
say("null distribution: mean %.3f, standard deviation %.3f, 2.5%% to 97.5%% = %.3f to %.3f", mean(null_r), sd(null_r), quantile(null_r,.025), quantile(null_r,.975))
say("labelings at or below the observed value: %d of %d, one-sided p = %.4f", sum(null_r <= o[1]), length(null_r), mean(null_r <= o[1]))
say("mean statistic by number of strata reassigned (Table IV):")
m <- tapply(null_r, swaps, mean); say("  swaps  %s", paste(sprintf("%6d", as.integer(names(m))), collapse="")); say("  mean r %s", paste(sprintf("%6.2f", m), collapse=""))
write.csv(data.frame(strata_reassigned=swaps, r=null_r), "results/reversal_permutation_null.csv", row.names=FALSE)

say("\n=== 3. Cross-fitted estimate: signature from two blocks, treatment effect from the other two ===")
half <- function(bl) {
  i <- cd$Block %in% bl
  des <- model.matrix(~ cd$Senescence[i] * cd$Treatment[i])
  v <- voom(counts[, i], des, lib.size = colSums(counts[, i]))
  f <- eBayes(lmFit(v, des))
  ci <- grep(":", colnames(des), value = TRUE)
  list(sen = f$coefficients[, 2], p = f$p.value[, 2], gdf_sen = f$coefficients[, 3] + f$coefficients[, ci])
}
splits <- list(c("blk1","blk2"), c("blk3","blk4"), c("blk1","blk3"), c("blk2","blk4"), c("blk1","blk4"), c("blk2","blk3"))
cf <- c()
for (j in seq(1, 6, by = 2)) for (d in 0:1) {
  A <- half(splits[[j + d]]); B <- half(splits[[j + 1 - d]])
  S <- names(sort(A$p))[1:1000]
  r <- cor(A$sen[S], B$gdf_sen[S]); cf <- c(cf, r)
  say("signature from %s, effect from %s: r = %.4f", paste(splits[[j + d]], collapse="+"), paste(splits[[j + 1 - d]], collapse="+"), r)
}
say("mean cross-fitted r = %.3f (range %.3f to %.3f)", mean(cf), min(cf), max(cf))
say("\nR %s, limma %s", as.character(getRversion()), as.character(packageVersion("limma")))
