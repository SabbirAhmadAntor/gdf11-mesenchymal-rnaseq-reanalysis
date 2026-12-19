suppressPackageStartupMessages({
  library(DESeq2); library(GEOquery); library(org.Hs.eg.db); library(limma)
  library(msigdbr); library(clusterProfiler); library(ggplot2); library(dplyr); library(patchwork)})
setwd("/run/media/antor/MY FILES/Desktop/Research projects (own)/8. Stem cell project")
dir.create("output_v4/figures", recursive=TRUE, showWarnings=FALSE)
dir.create("output_v4/tables",  recursive=TRUE, showWarnings=FALSE)
RPT <- "output_v4/report.txt"
say <- function(...) { t<-paste0(...); cat(t,"\n"); cat(t,"\n",file=RPT,append=TRUE) }
cat("GSE287646 figures + GSEA permutation\n", file=RPT)
TH <- theme_bw(base_size=10) + theme(panel.grid.minor=element_blank())
tif <- function(f,p,w,h) ggsave(paste0("output_v4/figures/",f), p, width=w, height=h,
                                dpi=300, device="tiff", compression="lzw")

counts <- read.table(gzfile("GSE287646_featureCounts_table.txt.gz"), header=TRUE,
                     row.names=1, check.names=FALSE, sep="\t")
meta <- pData(getGEO("GSE287646", GSEMatrix=TRUE)[[1]])
cd <- data.frame(row.names=gsub("Library name: ","",meta$description), GSM=rownames(meta),
  Senescence=ifelse(grepl("mmc\\+",tolower(meta$title)),"Senescent","Young"),
  Treatment=ifelse(grepl("gdf\\+",tolower(meta$title)),"GDF11","Control"), stringsAsFactors=FALSE)
cd <- cd[order(cd$GSM),]; cd$Block <- factor(paste0("blk",ceiling(seq_len(16)/4)))
cm <- intersect(colnames(counts), rownames(cd)); counts <- counts[,cm]; cd <- cd[cm,]
cd$Senescence <- factor(cd$Senescence, levels=c("Young","Senescent"))
cd$Treatment  <- factor(cd$Treatment,  levels=c("Control","GDF11"))
counts <- counts[rowSums(counts>=10)>=4,]
say("Genes: ", nrow(counts))

dds   <- DESeq(DESeqDataSetFromMatrix(counts, cd, ~ Block+Senescence+Treatment+Senescence:Treatment))
ddsnb <- DESeq(DESeqDataSetFromMatrix(counts, cd, ~ Senescence+Treatment+Senescence:Treatment))
IX <- "SenescenceSenescent.TreatmentGDF11"
r_sen <- results(dds, name="Senescence_Senescent_vs_Young")
r_gy  <- results(dds, name="Treatment_GDF11_vs_Control")
r_gs  <- results(dds, contrast=list(c("Treatment_GDF11_vs_Control", IX)))
symv  <- mapIds(org.Hs.eg.db, sub("\\..*$","",rownames(dds)), column="SYMBOL",
                keytype="ENSEMBL", multiVals="first")
names(symv) <- rownames(dds)

# ---------------- 1. GSEA FALSE-POSITIVE RATE UNDER PERMUTED SAMPLE LABELS
say("\n=== GSEA FALSE-POSITIVE RATE ===")
hm <- tryCatch(msigdbr(species="Homo sapiens", collection="H"),
               error=function(e) msigdbr(species="Homo sapiens", category="H"))
t2g <- dplyr::select(hm, gs_name, gene_symbol)
nsig <- function(rank) {
  nrow(as.data.frame(suppressWarnings(GSEA(rank, TERM2GENE=t2g, pvalueCutoff=0.05,
                                           seed=TRUE, verbose=FALSE)))) }
mkrank <- function(fit, which) {
  v <- fit[[which]]; names(v) <- symv[names(v)]
  v <- v[!is.na(names(v)) & !duplicated(names(v))]; sort(v, decreasing=TRUE) }
vfit <- function(trt) {
  des <- model.matrix(~ cd$Block + cd$Senescence*trt)
  f <- eBayes(lmFit(voom(counts, des, lib.size=colSums(counts)), des))
  ci <- grep(":", colnames(des), value=TRUE)
  ct <- setdiff(grep("trt", colnames(des), value=TRUE), ci)
  list(gy=f$t[,ct], gs=f$t[,ct]+f$t[,ci]) }
obs <- vfit(cd$Treatment)
o_gy <- nsig(mkrank(obs,"gy")); o_gs <- nsig(mkrank(obs,"gs"))
say(sprintf("Observed significant Hallmark sets: young arm %d, senescent arm %d", o_gy, o_gs))
strata <- split(seq_len(16), paste(cd$Block, cd$Senescence))
set.seed(7); NP <- 64
swaps <- matrix(runif(NP*8)>.5, NP, 8); pg <- matrix(NA, NP, 2)
for (i in 1:NP) {
  tp <- as.character(cd$Treatment)
  for (k in seq_along(strata)) if (swaps[i,k]) tp[strata[[k]]] <- rev(tp[strata[[k]]])
  f <- vfit(factor(tp, levels=c("Control","GDF11")))
  pg[i,] <- c(nsig(mkrank(f,"gy")), nsig(mkrank(f,"gs")))
  cat("  perm", i, "of", NP, ":", pg[i,], "\n") }
colnames(pg) <- c("young","senescent")
say(sprintf("Permuted labels, young arm:     median %.1f  mean %.1f  range %d-%d  frac>=obs %.3f",
    median(pg[,1]), mean(pg[,1]), min(pg[,1]), max(pg[,1]), mean(pg[,1]>=o_gy)))
say(sprintf("Permuted labels, senescent arm: median %.1f  mean %.1f  range %d-%d",
    median(pg[,2]), mean(pg[,2]), min(pg[,2]), max(pg[,2])))
say("Hallmark sets 'significant' under randomised labels quantify the FP rate of")
say("gene-permutation GSEA on correlated gene families at this sample size.")
write.csv(data.frame(pg), "output_v4/tables/gsea_permutation.csv", row.names=FALSE)

# ------------------------------------------------------------- FIGURES
vsd <- vst(dds, blind=FALSE)
pc  <- plotPCA(vsd, intgroup=c("Senescence","Treatment","Block"), returnData=TRUE)
pv  <- round(100*attr(pc,"percentVar"))
labs_pc <- labs(x=paste0("PC1 (",pv[1],"%)"), y=paste0("PC2 (",pv[2],"%)"))
f1 <- (ggplot(pc, aes(PC1,PC2,colour=Senescence,shape=Treatment)) + geom_point(size=2.6) +
        labs_pc + TH + ggtitle("A")) |
      (ggplot(pc, aes(PC1,PC2,colour=Block)) + geom_point(size=2.6) + labs_pc + TH + ggtitle("B"))
tif("Fig1_PCA.tiff", f1, 7.5, 3.2)

sc <- read.csv("output_v3/tables/senescence_scores.csv", row.names=1)
long <- do.call(rbind, lapply(c("SAUL_SEN_MAYO","FRIDMAN_SENESCENCE_UP","FRIDMAN_SENESCENCE_DN"),
  function(w) data.frame(set=sub("_SENESCENCE","",w), score=sc[[w]],
                         grp=paste(sc$Senescence, sc$Treatment))))
f2 <- ggplot(long, aes(grp, score, fill=grepl("Senescent",grp))) +
  geom_boxplot(outlier.shape=NA, show.legend=FALSE) + geom_jitter(width=.12,size=1.2) +
  facet_wrap(~set, scales="free_y") + TH + labs(x=NULL, y="mean z-score") +
  theme(axis.text.x=element_text(angle=35,hjust=1))
tif("Fig2_SenescenceScores.tiff", f2, 7.5, 3.2)

ns <- function(r) sum(!is.na(r$padj) & r$padj<0.05)
dc <- data.frame(model=rep(c("Unblocked","Blocked"),each=1),
                 n=c(ns(results(ddsnb,name="Senescence_Senescent_vs_Young")), ns(r_sen)))
pA <- ggplot(dc, aes(model,n,fill=model)) + geom_col(show.legend=FALSE, width=.6) +
  geom_text(aes(label=n), vjust=-.4, size=3) + TH + labs(x=NULL,y="senescence DEGs (padj<0.05)") +
  ggtitle("A") + expand_limits(y=max(dc$n)*1.12)
vd <- data.frame(l=r_sen$log2FoldChange, p=-log10(r_sen$padj))
vd <- vd[is.finite(vd$l) & is.finite(vd$p),]
pB <- ggplot(vd, aes(l,p)) + geom_point(alpha=.15,size=.5) +
  geom_hline(yintercept=-log10(.05), linetype=2) + TH +
  labs(x="log2 fold change (senescent vs young)", y="-log10 adjusted p") + ggtitle("B")
tif("Fig3_Blocking.tiff", pA|pB, 7.5, 3.4)

ph <- rbind(data.frame(p=r_gy$pvalue, arm="GDF11 in young"),
            data.frame(p=r_gs$pvalue, arm="GDF11 in senescent"))
pA <- ggplot(ph[!is.na(ph$p),], aes(p)) + geom_histogram(bins=50, fill="grey65", colour="white") +
  facet_wrap(~arm) + TH + labs(x="nominal p", y="genes") + ggtitle("A")
md <- data.frame(bm=r_gs$baseMean, se=r_gs$lfcSE); md <- md[!is.na(md$se) & md$bm>0,]
md$mde <- (qnorm(1-0.05/2)+qnorm(.8))*md$se
pB <- ggplot(md, aes(bm, mde)) + geom_point(alpha=.08,size=.4) + scale_x_log10() +
  geom_hline(yintercept=median(md$mde), colour="firebrick", linetype=2) + TH +
  labs(x="mean normalised count", y="minimum detectable log2FC (80% power)") + ggtitle("B")
tif("Fig4_GDF11_null.tiff", pA/pB, 7.5, 6)

pn <- read.csv("output_v3/tables/permutation_null.csv")$perm_r
pA <- ggplot(data.frame(r=pn), aes(r)) + geom_histogram(bins=40,fill="grey70",colour="white") +
  geom_vline(xintercept=-0.272, colour="firebrick", linewidth=.8) + TH +
  labs(x="reversal correlation", y="permutations") + ggtitle("A")
pB <- ggplot(data.frame(n=pg[,1]), aes(n)) + geom_histogram(binwidth=1,fill="grey70",colour="white") +
  geom_vline(xintercept=o_gy, colour="firebrick", linewidth=.8) + TH +
  labs(x="significant Hallmark sets under permuted labels", y="permutations") + ggtitle("B")
tif("Fig5_Cautions.tiff", pA|pB, 7.5, 3.2)

out <- as.data.frame(r_sen); out$SYMBOL <- symv
write.csv(out[order(out$padj),], "output_v4/tables/S1_senescence_DE.csv")
say("\nFigures written as TIFF/LZW at 300 dpi, 7.5 in wide. Done.")
