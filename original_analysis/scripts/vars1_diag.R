suppressPackageStartupMessages({library(DESeq2); library(GEOquery); library(org.Hs.eg.db)})
setwd("/run/media/antor/MY FILES/Desktop/Research projects (own)/8. Stem cell project/SUBMISSION_v1")
RPT <- "tables/vars1_diag.txt"; cat("VARS1 diagnostics + SE comparison\n", file=RPT)
say <- function(...) { t<-paste0(...); cat(t,"\n"); cat(t,"\n",file=RPT,append=TRUE) }
raw <- read.table(gzfile("data/GSE287646_featureCounts_table.txt.gz"), header=TRUE,
                  row.names=1, check.names=FALSE, sep="\t")
meta <- pData(getGEO("GSE287646", GSEMatrix=TRUE)[[1]])
cd <- data.frame(row.names=gsub("Library name: ","",meta$description), GSM=rownames(meta),
  Sen=ifelse(grepl("mmc\\+",tolower(meta$title)),"Senescent","Young"),
  Trt=ifelse(grepl("gdf\\+",tolower(meta$title)),"GDF11","Control"), stringsAsFactors=FALSE)
cd <- cd[order(cd$GSM),]; cd$Blk <- factor(paste0("b",ceiling(seq_len(16)/4)))
cmn <- intersect(colnames(raw), rownames(cd)); raw <- raw[,cmn]; cd <- cd[cmn,]
cd$Sen <- factor(cd$Sen, levels=c("Young","Senescent")); cd$Trt <- factor(cd$Trt, levels=c("Control","GDF11"))
f <- raw[rowSums(raw>=10)>=4,]
dds <- DESeq(DESeqDataSetFromMatrix(f, cd, ~ Blk + Sen + Trt + Sen:Trt))
key <- sub("\\..*$","",rownames(dds))
say("Library sizes (millions): ", paste(round(colSums(raw)/1e6,1), collapse=" "))
say("\n=== VARS1 and paralog VARS2: RAW counts, Young arm, by block ===")
for (sym in c("VARS1","VARS2")) {
  e <- mapIds(org.Hs.eg.db, sym, "ENSEMBL","SYMBOL", multiVals="first")
  i <- which(sub("\\..*$","",rownames(raw)) == e)
  if (!length(i)) { say(sym, ": absent from matrix"); next }
  for (arm in c("Control","GDF11")) {
    j <- which(cd$Sen=="Young" & cd$Trt==arm)
    j <- j[order(cd$Blk[j])]
    say(sprintf("%-6s %-8s %s", sym, arm, paste(sprintf("%6d", as.integer(raw[i,j])), collapse=" ")))
  }
}
say("A reciprocal VARS1/VARS2 pattern would suggest multi-mapping.")
say("\n=== SE comparison: is the arm asymmetry dispersion? ===")
IX <- "SenSenescent.TrtGDF11"
ry <- results(dds, name="Trt_GDF11_vs_Control")
rs <- results(dds, contrast=list(c("Trt_GDF11_vs_Control", IX)))
say(sprintf("GDF11 in proliferating: median SE %.4f   frac p<0.05 %.4f   median |LFC| %.4f",
    median(ry$lfcSE,na.rm=TRUE), mean(ry$pvalue<0.05,na.rm=TRUE), median(abs(ry$log2FoldChange),na.rm=TRUE)))
say(sprintf("GDF11 in senescent:     median SE %.4f   frac p<0.05 %.4f   median |LFC| %.4f",
    median(rs$lfcSE,na.rm=TRUE), mean(rs$pvalue<0.05,na.rm=TRUE), median(abs(rs$log2FoldChange),na.rm=TRUE)))
say("If the two SEs are comparable, the asymmetry supports an arm-specific response")
say("difference. If the senescent SE is materially larger, it is dispersion.")
