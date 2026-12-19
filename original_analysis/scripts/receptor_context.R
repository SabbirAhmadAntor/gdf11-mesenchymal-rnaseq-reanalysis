suppressPackageStartupMessages({library(GEOquery); library(org.Hs.eg.db)})
setwd("/run/media/antor/MY FILES/Desktop/Research projects (own)/8. Stem cell project/SUBMISSION_v1")
RPT <- "tables/receptor_context.txt"; cat("Receptor expression in context\n", file=RPT)
say <- function(...) { t<-paste0(...); cat(t,"\n"); cat(t,"\n",file=RPT,append=TRUE) }
counts <- read.table(gzfile("data/GSE287646_featureCounts_table.txt.gz"), header=TRUE,
                     row.names=1, check.names=FALSE, sep="\t")
counts <- counts[rowSums(counts>=10)>=4,]
cpm <- t(t(counts)/colSums(counts))*1e6
rownames(cpm) <- sub("\\..*$","",rownames(cpm))
m <- rowMeans(cpm)
say("All expressed genes: median ", round(median(m),2), " CPM; 25th pct ",
    round(quantile(m,.25),2), "; 10th pct ", round(quantile(m,.10),2))
for (sym in c("ACVR2A","ACVR2B","ACVR1B","ACVR1C","TGFBR1","TGFBR2","SMAD2","SMAD3","SMAD4","GDF11","MSTN","FST")) {
  e <- mapIds(org.Hs.eg.db, sym, "ENSEMBL","SYMBOL", multiVals="first")
  if (is.na(e) || !(e %in% rownames(cpm))) { say(sprintf("%-8s filtered out (below 10 counts in 4 samples)", sym)); next }
  say(sprintf("%-8s %7.1f CPM   percentile %.1f", sym, m[e], 100*mean(m < m[e])))
}
say("\nPercentile is the share of expressed genes below this level.")
