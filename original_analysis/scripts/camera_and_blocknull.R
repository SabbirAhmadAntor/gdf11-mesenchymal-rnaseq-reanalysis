suppressPackageStartupMessages({
  library(DESeq2); library(GEOquery); library(org.Hs.eg.db)
  library(limma); library(msigdbr)})
setwd("/run/media/antor/MY FILES/Desktop/Research projects (own)/8. Stem cell project/SUBMISSION_v1")
RPT <- "tables/camera_blocknull.txt"; cat("CAMERA + block null\n", file=RPT)
say <- function(...) { t<-paste0(...); cat(t,"\n"); cat(t,"\n",file=RPT,append=TRUE) }

counts <- read.table(gzfile("data/GSE287646_featureCounts_table.txt.gz"), header=TRUE,
                     row.names=1, check.names=FALSE, sep="\t")
meta <- pData(getGEO("GSE287646", GSEMatrix=TRUE)[[1]])
cd <- data.frame(row.names=gsub("Library name: ","",meta$description), GSM=rownames(meta),
  Sen=ifelse(grepl("mmc\\+",tolower(meta$title)),"Senescent","Young"),
  Trt=ifelse(grepl("gdf\\+",tolower(meta$title)),"GDF11","Control"), stringsAsFactors=FALSE)
cd <- cd[order(cd$GSM),]; cd$Blk <- factor(paste0("b",ceiling(seq_len(16)/4)))
cm <- intersect(colnames(counts), rownames(cd)); counts <- counts[,cm]; cd <- cd[cm,]
cd$Sen <- factor(cd$Sen, levels=c("Young","Senescent"))
cd$Trt <- factor(cd$Trt, levels=c("Control","GDF11"))
counts <- counts[rowSums(counts>=10)>=4,]
sym <- mapIds(org.Hs.eg.db, sub("\\..*$","",rownames(counts)), column="SYMBOL",
              keytype="ENSEMBL", multiVals="first")

say("\n=== 1. CAMERA: competitive test accounting for inter-gene correlation ===")
hm <- tryCatch(msigdbr(species="Homo sapiens", collection="H"),
               error=function(e) msigdbr(species="Homo sapiens", category="H"))
sets <- split(hm$gene_symbol, hm$gs_name)
index <- lapply(sets, function(g) which(sym %in% g))
index <- index[sapply(index, length) >= 10]
say("Hallmark sets testable: ", length(index))
des <- model.matrix(~ Blk + Sen*Trt, cd)
v <- voom(counts, des, lib.size=colSums(counts))
ci <- grep(":", colnames(des), value=TRUE)
ct <- setdiff(grep("^Trt", colnames(des), value=TRUE), ci)
cvec <- function(add) { z <- numeric(ncol(des)); names(z) <- colnames(des)
                        z[ct] <- 1; if (add) z[ci] <- 1; z }
cons <- list(gdf_young = cvec(FALSE), gdf_sen = cvec(TRUE))
for (arm in c("gdf_young","gdf_sen")) {
  r <- camera(v, index, des, contrast=cons[[arm]])
  say(sprintf("\n--- %s --- sets at FDR 0.05: %d", arm, sum(r$FDR < 0.05)))
  say(paste(capture.output(print(head(r[,c("NGenes","Direction","PValue","FDR")], 5), digits=3)),
            collapse="\n"))
}
say("\nINTERPRETATION: zero sets at FDR 0.05 upgrades the null from 'no single gene'")
say("to 'no coordinated pathway-level signal' by a test that handles gene correlation.")

say("\n=== 2. BLOCK NULL: is 11,143 an artifact of adding any 3-df factor? ===")
fitDE <- function(blk) {
  d <- if (is.null(blk)) model.matrix(~ Sen*Trt, cd) else model.matrix(~ blk + Sen*Trt, cd)
  vv <- voom(counts, d, lib.size=colSums(counts))
  f <- eBayes(lmFit(vv, d))
  cs <- setdiff(grep("SenSenescent", colnames(d), value=TRUE), grep(":", colnames(d), value=TRUE))
  sum(p.adjust(f$p.value[,cs], "BH") < 0.05)
}
real <- fitDE(cd$Blk); unbl <- fitDE(NULL)
say(sprintf("unblocked %d   true block %d", unbl, real))
set.seed(11); NP <- 40; rnd <- numeric(NP)
for (i in 1:NP) {
  b <- character(16)
  for (g in unique(paste(cd$Sen, cd$Trt))) {
    j <- which(paste(cd$Sen, cd$Trt) == g); b[j] <- sample(paste0("b",1:4))
  }
  rnd[i] <- fitDE(factor(b))
}
say(sprintf("random balanced blocks: median %.0f  mean %.0f  range %d-%d  frac >= true %.3f",
            median(rnd), mean(rnd), min(rnd), max(rnd), mean(rnd >= real)))

say("\n=== 3. Is the gain just block 1? ===")
b1 <- factor(ifelse(cd$Blk=="b1","b1","rest"))
say(sprintf("block1-vs-rest (1 df) %d   full 4-level block (3 df) %d   unblocked %d",
            fitDE(b1), real, unbl))
say("If block1-vs-rest recovers most of the gain, the structure is one aberrant")
say("replicate rather than a four-block design. Report whichever is true.")
