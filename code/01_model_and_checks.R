# 01_model_and_checks.R
# Differential expression, block sensitivity, equivalence tests, sensitivity bounds and VARS1 checks
# for the re-analysis of GEO series GSE287646. Run from the top folder of this deposit:
#   Rscript code/01_model_and_checks.R 2>&1 | tee results/01_model_and_checks_log.txt
# Sample labels follow the column order of the deposited matrix (GSM8749322 to GSM8749337):
# rep1 to rep4, and within each replicate MMC-/GDF-, MMC-/GDF+, MMC+/GDF-, MMC+/GDF+.
suppressPackageStartupMessages(library(DESeq2))
DATA <- "data/GSE287646_featureCounts_table.txt.gz"
dir.create("results", showWarnings=FALSE)
raw <- read.table(gzfile(DATA), header=TRUE, row.names=1, check.names=FALSE, sep="\t")
stopifnot(ncol(raw) == 16)
cd <- data.frame(row.names=colnames(raw),
  Sen=factor(rep(c("Young","Young","Senescent","Senescent"),4), levels=c("Young","Senescent")),
  Trt=factor(rep(c("Control","GDF11"),8), levels=c("Control","GDF11")),
  Blk=factor(paste0("b",rep(1:4,each=4))))
say <- function(...) cat(sprintf(...),"\n")
f <- raw[rowSums(raw>=10)>=4,]
say("genes in matrix: %d | genes after filter (>= 10 counts in >= 4 samples): %d", nrow(raw), nrow(f))
dds  <- DESeq(DESeqDataSetFromMatrix(f,cd,~Blk+Sen+Trt+Sen:Trt),quiet=TRUE)
dds0 <- DESeq(DESeqDataSetFromMatrix(f,cd,~Sen+Trt+Sen:Trt),quiet=TRUE)
IX <- "SenSenescent.TrtGDF11"
getres <- function(d, ...) list(
  Senescence=results(d,name="Sen_Senescent_vs_Young", ...),
  GDF11_prol=results(d,name="Trt_GDF11_vs_Control", ...),
  GDF11_sen =results(d,contrast=list(c("Trt_GDF11_vs_Control",IX)), ...),
  Interaction=results(d,name=IX, ...))
nsig <- function(r) sum(r$padj<0.05, na.rm=TRUE)
vars1 <- grep("^ENSG00000204394\\.",rownames(f))

say("\n=== 1. Model comparison (Table I) ===")
rs0 <- getres(dds0); rs <- getres(dds)
for (n in names(rs)) say("%-11s genes at FDR 0.05: unblocked %5d, blocked %5d | median |LFC| %.3f, %.3f | median SE %.3f, %.3f | nominal p<0.05 (blocked) %.1f%%",
  n, nsig(rs0[[n]]), nsig(rs[[n]]), median(abs(rs0[[n]]$log2FoldChange)), median(abs(rs[[n]]$log2FoldChange)),
  median(rs0[[n]]$lfcSE), median(rs[[n]]$lfcSE), 100*mean(rs[[n]]$pvalue<0.05,na.rm=TRUE))
say("senescence genes tested against a twofold change (lfcThreshold = 1): %d", nsig(results(dds,name="Sen_Senescent_vs_Young",lfcThreshold=1)))
say("VARS1, GDF11 in proliferating cells: LFC %+.3f, adjusted p %.4g", rs$GDF11_prol$log2FoldChange[vars1], rs$GDF11_prol$padj[vars1])

say("\n=== 2. Leave one block out (same genes, ~ Block + Senescence * Treatment) ===")
for (b in paste0("b",1:4)) {
  k <- cd$Blk!=b
  d <- DESeq(DESeqDataSetFromMatrix(f[,k],droplevels(cd[k,]),~Blk+Sen+Trt+Sen:Trt),quiet=TRUE)
  r <- getres(d)
  say("without %s: senescence genes %5d (median SE %.3f) | GDF11 prol. %d | GDF11 sen. %d | interaction %d | VARS1 adjusted p %.3g",
      b, nsig(r$Senescence), median(r$Senescence$lfcSE), nsig(r$GDF11_prol), nsig(r$GDF11_sen), nsig(r$Interaction), r$GDF11_prol$padj[vars1])
}

say("\n=== 3. Equivalence (TOST on the Wald scale, altHypothesis = 'lessAbs', BH FDR 0.05, default independent filtering) ===")
eqp <- list()
for (thr in c(log2(1.5), 1)) {
  r <- getres(dds, lfcThreshold=thr, altHypothesis="lessAbs")
  for (n in c("GDF11_prol","GDF11_sen","Interaction")) {
    eq <- !is.na(r[[n]]$padj) & r[[n]]$padj<0.05
    q <- cut(rank(r[[n]]$baseMean)/length(eq), c(0,.25,.5,.75,1), labels=paste0("Q",1:4))
    say("margin %.1f-fold %-11s equivalent %5d of %d (%.1f%%) | by expression quartile Q1..Q4: %s",
        2^thr, n, sum(eq), length(eq), 100*mean(eq), paste(sprintf("%.1f",100*tapply(eq,q,mean)),collapse=" "))
    eqp[[sprintf("equiv_padj_%s_%.1ffold", n, 2^thr)]] <- r[[n]]$padj
  }
}

say("\n=== 4. Post hoc sensitivity bound (80 percent probability, from the fitted standard errors) ===")
z1 <- qnorm(.975)+qnorm(.8); z2 <- qnorm(1-0.05/nrow(f)/2)+qnorm(.8)
for (n in c("GDF11_prol","GDF11_sen","Interaction")) { se <- rs[[n]]$lfcSE
  say("%-11s nominal %.3f log2 (%.2f-fold) | Bonferroni %.3f log2 (%.2f-fold) | top expression quartile, nominal %.3f",
      n, z1*median(se), 2^(z1*median(se)), z2*median(se), 2^(z2*median(se)),
      z1*median(se[rs[[n]]$baseMean>=quantile(rs[[n]]$baseMean,.75)])) }

say("\n=== 5. VARS1 diagnostics ===")
ck <- assays(dds)[["cooks"]][vars1,]
say("raw counts, samples 1..16: %s", paste(as.integer(f[vars1,]),collapse=" "))
say("largest Cook's distance %.2f (sample %s); DESeq2 cutoff qf(0.99, 7, 9) = %.2f", max(ck), names(which.max(ck)), qf(.99,7,16-7))
iv <- grep("^ENSG00000204394\\.",rownames(raw))
say("neighboring rows of the matrix (annotation order), raw counts:")
for (j in (iv-4):(iv+4)) say("  %-20s %s%s", rownames(raw)[j], paste(sprintf("%5d",as.integer(raw[j,])),collapse=""), ifelse(j==iv,"  <- VARS1",""))

tab <- data.frame(gene_id=rownames(dds), baseMean=rs$Senescence$baseMean)
for (n in names(rs)) { r <- rs[[n]]
  tab[[paste0(n,"_log2FC")]] <- r$log2FoldChange; tab[[paste0(n,"_SE")]] <- r$lfcSE
  tab[[paste0(n,"_p")]] <- r$pvalue; tab[[paste0(n,"_padj")]] <- r$padj }
tab <- cbind(tab, as.data.frame(eqp))
write.csv(tab, "results/de_results_blocked_model.csv", row.names=FALSE)
say("\nwrote results/de_results_blocked_model.csv (%d genes)", nrow(tab))
say("R %s, DESeq2 %s", as.character(getRversion()), as.character(packageVersion("DESeq2")))
