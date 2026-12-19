suppressPackageStartupMessages({
  library(DESeq2); library(GEOquery); library(org.Hs.eg.db); library(limma); library(msigdbr)})
setwd("/run/media/antor/MY FILES/Desktop/Research projects (own)/8. Stem cell project/SUBMISSION_v1")
RPT <- "tables/camera_sensitivity.txt"; cat("CAMERA sensitivity\n", file=RPT)
say <- function(...) { t<-paste0(...); cat(t,"\n"); cat(t,"\n",file=RPT,append=TRUE) }
counts <- read.table(gzfile("data/GSE287646_featureCounts_table.txt.gz"), header=TRUE,
                     row.names=1, check.names=FALSE, sep="\t")
meta <- pData(getGEO("GSE287646", GSEMatrix=TRUE)[[1]])
cd <- data.frame(row.names=gsub("Library name: ","",meta$description), GSM=rownames(meta),
  Sen=ifelse(grepl("mmc\\+",tolower(meta$title)),"Senescent","Young"),
  Trt=ifelse(grepl("gdf\\+",tolower(meta$title)),"GDF11","Control"), stringsAsFactors=FALSE)
cd <- cd[order(cd$GSM),]; cd$Blk <- factor(paste0("b",ceiling(seq_len(16)/4)))
cmn <- intersect(colnames(counts), rownames(cd)); counts <- counts[,cmn]; cd <- cd[cmn,]
cd$Sen <- factor(cd$Sen, levels=c("Young","Senescent"))
cd$Trt <- factor(cd$Trt, levels=c("Control","GDF11"))
counts <- counts[rowSums(counts>=10)>=4,]
sym <- mapIds(org.Hs.eg.db, sub("\\..*$","",rownames(counts)), column="SYMBOL",
              keytype="ENSEMBL", multiVals="first")
hm <- tryCatch(msigdbr(species="Homo sapiens", collection="H"),
               error=function(e) msigdbr(species="Homo sapiens", category="H"))
sets <- split(hm$gene_symbol, hm$gs_name)
index <- lapply(sets, function(g) which(sym %in% g)); index <- index[sapply(index,length)>=10]
des <- model.matrix(~ Blk + Sen*Trt, cd)
v <- voom(counts, des, lib.size=colSums(counts))
ci <- grep(":", colnames(des), value=TRUE)
ct <- setdiff(grep("^Trt", colnames(des), value=TRUE), ci)
cvec <- function(add){z<-numeric(ncol(des));names(z)<-colnames(des);z[ct]<-1;if(add)z[ci]<-1;z}

say("\n=== A. inter-gene correlation: preset 0.01 vs estimated from data ===")
for (lab in c("preset 0.01","estimated")) {
  igc <- if (lab=="estimated") NA else 0.01
  for (arm in c("young","sen")) {
    r <- camera(v, index, des, contrast=cvec(arm=="sen"), inter.gene.cor=igc)
    say(sprintf("%-12s %-6s sets FDR<0.05: %2d   top: %s (FDR %.3g)",
        lab, arm, sum(r$FDR<0.05), rownames(r)[1], r$FDR[1]))
  }
}
say("\nIf the three sets vanish when the correlation is estimated, the preset was")
say("doing the work and the result should not be reported as signal.")

say("\n=== B. are the three sets just high-expression sets? ===")
bm <- rowMeans(v$E)
tops <- c("HALLMARK_OXIDATIVE_PHOSPHORYLATION","HALLMARK_MYC_TARGETS_V1","HALLMARK_MTORC1_SIGNALING")
say(sprintf("all genes: median log-CPM %.2f", median(bm)))
for (g in tops) say(sprintf("%-38s median log-CPM %.2f", g, median(bm[index[[g]]])))
f <- eBayes(lmFit(v, des))
st <- f$t[, ct]
q <- cut(bm, quantile(bm, 0:4/4), include.lowest=TRUE, labels=c("Q1","Q2","Q3","Q4"))
say("\nmean moderated t for GDF11-in-young, by expression quartile:")
say(paste(capture.output(round(tapply(st, q, mean), 3)), collapse="\n"))
say("A gradient across quartiles indicates an expression-level artifact rather than")
say("pathway biology, since these three sets sit in the top quartile.")
