suppressPackageStartupMessages({library(DESeq2); library(GEOquery); library(org.Hs.eg.db); library(msigdbr)})
setwd("/run/media/antor/MY FILES/Desktop/Research projects (own)/8. Stem cell project/SUBMISSION_v1")
RPT <- "tables/final_checks.txt"; cat("Final checks\n", file=RPT)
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
sym <- mapIds(org.Hs.eg.db, key, "SYMBOL","ENSEMBL", multiVals="first")
ry <- results(dds, name="Trt_GDF11_vs_Control")

say("\n=== 1. tRNA SYNTHETASES + ATF4 TARGETS, GDF11 in proliferating ===")
ars <- c("VARS1","IARS1","LARS1","MARS1","AARS1","CARS1","EPRS1","GARS1","HARS1","KARS1",
         "NARS1","QARS1","RARS1","SARS1","TARS1","WARS1","YARS1","DARS1","FARSA","FARSB")
atf <- c("ATF4","DDIT3","ASNS","TRIB3","CEBPB","SESN2")
for (grp in list(ARS=ars, ATF4_targets=atf)) {
  say("--- ", names(which(sapply(list(ARS=ars, ATF4_targets=atf), identical, grp)))[1], " ---")
  for (g in grp) {
    i <- which(sym == g)
    if (!length(i)) { say(sprintf("%-7s not expressed", g)); next }
    say(sprintf("%-7s LFC %+6.3f  p %.4f  padj %s", g, ry$log2FoldChange[i[1]],
        ry$pvalue[i[1]], ifelse(is.na(ry$padj[i[1]]), "NA", sprintf("%.4f", ry$padj[i[1]]))))
  }
}
say("Coordinated movement = integrated stress response. VARS1 alone = gene-specific.")

say("\n=== 2. FRIDMAN-DOWN: where did the genes go? ===")
cgp <- tryCatch(msigdbr(species="Homo sapiens", collection="C2", subcollection="CGP"),
                error=function(e) msigdbr(species="Homo sapiens", category="C2", subcategory="CGP"))
allsym <- mapIds(org.Hs.eg.db, sub("\\..*$","",rownames(raw)), "SYMBOL","ENSEMBL", multiVals="first")
for (w in c("FRIDMAN_SENESCENCE_DN","FRIDMAN_SENESCENCE_UP","SAUL_SEN_MAYO")) {
  g <- unique(cgp$gene_symbol[cgp$gs_name == w])
  say(sprintf("%-24s set %3d | in matrix %3d | after filter %3d",
      w, length(g), sum(g %in% allsym), sum(g %in% sym)))
}
say("set vs in-matrix gap = symbol mapping loss; in-matrix vs after-filter = expression filtering.")

say("\n=== 3. DEG COUNTS AT lfcThreshold = 1 ===")
d2 <- results(dds, name="Sen_Senescent_vs_Young", lfcThreshold=1)
say(sprintf("Senescence, padj<0.05 with |LFC|>1 tested formally: %d (vs %d at threshold 0)",
    sum(d2$padj<0.05, na.rm=TRUE),
    sum(results(dds, name="Sen_Senescent_vs_Young")$padj<0.05, na.rm=TRUE)))
