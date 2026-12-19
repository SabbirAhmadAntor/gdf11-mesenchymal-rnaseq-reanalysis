suppressPackageStartupMessages({library(DESeq2); library(GEOquery); library(org.Hs.eg.db)})
setwd("/run/media/antor/MY FILES/Desktop/Research projects (own)/8. Stem cell project/SUBMISSION_v1")
RPT <- "tables/receptor_check.txt"; cat("Receptor and target check\n", file=RPT)
say <- function(...) { t<-paste0(...); cat(t,"\n"); cat(t,"\n",file=RPT,append=TRUE) }
counts <- read.table(gzfile("data/GSE287646_featureCounts_table.txt.gz"), header=TRUE,
                     row.names=1, check.names=FALSE, sep="\t")
gse <- getGEO("GSE287646", GSEMatrix=TRUE)[[1]]; meta <- pData(gse)
say("\n=== SAMPLE TITLES AS DEPOSITED ===")
for (i in seq_len(nrow(meta))) say(sprintf("%s  |  %s", rownames(meta)[i], meta$title[i]))

cd <- data.frame(row.names=gsub("Library name: ","",meta$description), GSM=rownames(meta),
  Sen=ifelse(grepl("mmc\\+",tolower(meta$title)),"Senescent","Young"),
  Trt=ifelse(grepl("gdf\\+",tolower(meta$title)),"GDF11","Control"), stringsAsFactors=FALSE)
cd <- cd[order(cd$GSM),]; cd$Blk <- factor(paste0("b",ceiling(seq_len(16)/4)))
cmn <- intersect(colnames(counts), rownames(cd)); counts <- counts[,cmn]; cd <- cd[cmn,]
cd$Sen <- factor(cd$Sen, levels=c("Young","Senescent")); cd$Trt <- factor(cd$Trt, levels=c("Control","GDF11"))
counts <- counts[rowSums(counts>=10)>=4,]
cpm <- t(t(counts)/colSums(counts))*1e6
rownames(cpm) <- sub("\\..*$","",rownames(cpm))
g <- function(sym) { e <- mapIds(org.Hs.eg.db, sym, "ENSEMBL","SYMBOL", multiVals="first")
                     if (is.na(e) || !(e %in% rownames(cpm))) return(NULL); cpm[e,] }
say("\n=== GDF11 RECEPTORS AND SMADs (mean CPM by group) ===")
for (sym in c("ACVR1B","ACVR1C","ACVR2A","ACVR2B","TGFBR1","SMAD2","SMAD3","SMAD4","TGFBR2")) {
  v <- g(sym); if (is.null(v)) { say(sprintf("%-8s not detected after filtering", sym)); next }
  m <- tapply(v, paste(cd$Sen, cd$Trt), mean)
  say(sprintf("%-8s %s", sym, paste(sprintf("%s=%.1f", names(m), m), collapse="  ")))
}
say("\nBelow ~1 CPM means the receptor is effectively absent and the null is about the model.")

say("\n=== CANONICAL TGF-beta / SMAD TARGETS: GDF11 effect ===")
dds <- DESeq(DESeqDataSetFromMatrix(counts, cd, ~ Blk + Sen + Trt + Sen:Trt))
IX <- "SenSenescent.TrtGDF11"
rs <- list(young=results(dds, name="Trt_GDF11_vs_Control"),
           sen  =results(dds, contrast=list(c("Trt_GDF11_vs_Control", IX))))
ens <- mapIds(org.Hs.eg.db, c("SERPINE1","SMAD7","SKIL","PMEPA1","JUNB","CDKN2B"),
              "ENSEMBL","SYMBOL", multiVals="first")
key <- sub("\\..*$","",rownames(dds))
for (sym in names(ens)) {
  i <- which(key == ens[[sym]]); if (!length(i)) { say(sprintf("%-9s absent", sym)); next }
  say(sprintf("%-9s young LFC %+.3f (p %.3f)   senescent LFC %+.3f (p %.3f)", sym,
      rs$young$log2FoldChange[i], rs$young$pvalue[i],
      rs$sen$log2FoldChange[i],   rs$sen$pvalue[i]))
}
say("\nConsistent small positive shifts suggest weak ligand engagement; nothing moving")
say("suggests the ligand was inactive by collection time.")

say("\n=== THE ONE SIGNIFICANT GENE ===")
r <- rs$young; hit <- which(!is.na(r$padj) & r$padj < 0.05)
if (length(hit)) for (i in hit) say(sprintf("%s  LFC %+.3f  padj %.4g",
  mapIds(org.Hs.eg.db, key[i], "SYMBOL","ENSEMBL", multiVals="first"),
  r$log2FoldChange[i], r$padj[i])) else say("none at padj<0.05")

say("\n=== FRIDMAN-DOWN MAPPING LOSS ===")
say("Genes surviving the count filter: ", nrow(counts), " of 60,649")
say("Check whether the 12/? shortfall is filtering or symbol mapping.")
