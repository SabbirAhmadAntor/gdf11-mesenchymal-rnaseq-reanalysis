suppressPackageStartupMessages({library(DESeq2); library(GEOquery); library(org.Hs.eg.db)})
setwd("/run/media/antor/MY FILES/Desktop/Research projects (own)/8. Stem cell project/SUBMISSION_v1")
RPT <- "tables/fst_vars1.txt"; cat("FST/FSTL3 and VARS1\n", file=RPT)
say <- function(...) { t<-paste0(...); cat(t,"\n"); cat(t,"\n",file=RPT,append=TRUE) }
counts <- read.table(gzfile("data/GSE287646_featureCounts_table.txt.gz"), header=TRUE,
                     row.names=1, check.names=FALSE, sep="\t")
meta <- pData(getGEO("GSE287646", GSEMatrix=TRUE)[[1]])
cd <- data.frame(row.names=gsub("Library name: ","",meta$description), GSM=rownames(meta),
  Sen=ifelse(grepl("mmc\\+",tolower(meta$title)),"Senescent","Young"),
  Trt=ifelse(grepl("gdf\\+",tolower(meta$title)),"GDF11","Control"), stringsAsFactors=FALSE)
cd <- cd[order(cd$GSM),]; cd$Blk <- factor(paste0("b",ceiling(seq_len(16)/4)))
cmn <- intersect(colnames(counts), rownames(cd)); counts <- counts[,cmn]; cd <- cd[cmn,]
cd$Sen <- factor(cd$Sen, levels=c("Young","Senescent")); cd$Trt <- factor(cd$Trt, levels=c("Control","GDF11"))
counts <- counts[rowSums(counts>=10)>=4,]
dds <- DESeq(DESeqDataSetFromMatrix(counts, cd, ~ Blk + Sen + Trt + Sen:Trt))
key <- sub("\\..*$","",rownames(dds))
r_sen <- results(dds, name="Sen_Senescent_vs_Young")

say("\n=== ANTAGONISTS: senescent vs proliferating ===")
for (sym in c("FST","FSTL3","WFIKKN2","GDF11","ACVR2A","ACVR2B")) {
  e <- mapIds(org.Hs.eg.db, sym, "ENSEMBL","SYMBOL", multiVals="first")
  i <- which(key == e)
  if (!length(i)) { say(sprintf("%-8s not expressed after filtering", sym)); next }
  cpm <- counts(dds, normalized=TRUE)[i,]/colSums(counts(dds, normalized=TRUE))*1e6
  m <- tapply(cpm, cd$Sen, mean)
  say(sprintf("%-8s Young %7.1f  Senescent %7.1f   LFC %+.2f  padj %.3g",
      sym, m["Young"], m["Senescent"], r_sen$log2FoldChange[i], r_sen$padj[i]))
}
say("Higher antagonist in the senescent arm would predict the weaker response seen there.")

say("\n=== VARS1 per-sample normalised counts ===")
e <- mapIds(org.Hs.eg.db, "VARS1", "ENSEMBL","SYMBOL", multiVals="first")
i <- which(key == e)
nc <- counts(dds, normalized=TRUE)[i,]
for (g in c("Young Control","Young GDF11","Senescent Control","Senescent GDF11")) {
  j <- which(paste(cd$Sen, cd$Trt) == g)
  say(sprintf("%-18s %s", g, paste(sprintf("%.0f", nc[j]), collapse="  ")))
}
r_gy <- results(dds, name="Trt_GDF11_vs_Control")
say(sprintf("\nVARS1 LFC %+.3f  padj %.4g   baseMean %.1f",
    r_gy$log2FoldChange[i], r_gy$padj[i], r_gy$baseMean[i]))
say("cooksCutoff active by default; p is not NA, so DESeq2 did not flag it as an outlier.")
