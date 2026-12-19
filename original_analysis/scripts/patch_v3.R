suppressPackageStartupMessages({
  library(DESeq2); library(GEOquery); library(org.Hs.eg.db); library(msigdbr); library(ggplot2)})
setwd("/run/media/antor/MY FILES/Desktop/Research projects (own)/8. Stem cell project")
RPT <- "output_v3/report.txt"
say <- function(...) { t <- paste0(...); cat(t,"\n"); cat(t,"\n",file=RPT,append=TRUE) }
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
dds <- DESeq(DESeqDataSetFromMatrix(counts, cd, ~ Block + Senescence + Treatment + Senescence:Treatment))
IX <- "SenescenceSenescent.TreatmentGDF11"

say("\n=== 4. SENESCENCE SCORING (patched) ===")
cgp <- tryCatch(msigdbr(species="Homo sapiens", collection="C2", subcollection="CGP"),
        error=function(e) msigdbr(species="Homo sapiens", category="C2", subcategory="CGP"))
vsd <- assay(vst(dds, blind=FALSE))
rownames(vsd) <- mapIds(org.Hs.eg.db, sub("\\..*$","",rownames(vsd)),
                        column="SYMBOL", keytype="ENSEMBL", multiVals="first")
vsd <- vsd[!is.na(rownames(vsd)) & !duplicated(rownames(vsd)),]
z <- t(scale(t(vsd))); scores <- list()
for (w in c("SAUL_SEN_MAYO","FRIDMAN_SENESCENCE_UP","FRIDMAN_SENESCENCE_DN")) {
  g <- intersect(unique(cgp$gene_symbol[cgp$gs_name==w]), rownames(z))
  scores[[w]] <- colMeans(z[g,,drop=FALSE]); say(sprintf("%-24s %3d genes", w, length(g)))
}
sc <- as.data.frame(scores)
ag <- aggregate(sc, list(Group=paste(cd$Senescence, cd$Treatment)), mean)
ag[-1] <- round(ag[-1], 3)
say("\nMean z-score by group:"); say(paste(capture.output(print(ag,row.names=FALSE)),collapse="\n"))
for (w in names(scores)) {
  ts <- t.test(scores[[w]] ~ cd$Senescence)
  tg <- t.test(scores[[w]][cd$Senescence=="Senescent"] ~ cd$Treatment[cd$Senescence=="Senescent"])
  say(sprintf("%-24s sen vs young: t=%6.2f p=%.3g  |  GDF11 within senescent: t=%5.2f p=%.3f",
              w, ts$statistic, ts$p.value, tg$statistic, tg$p.value))
}
sc$Senescence <- cd$Senescence; sc$Treatment <- cd$Treatment; sc$Block <- cd$Block
write.csv(sc, "output_v3/tables/senescence_scores.csv")
long <- do.call(rbind, lapply(names(scores), function(w)
  data.frame(set=w, score=scores[[w]], Senescence=cd$Senescence, Treatment=cd$Treatment)))
ggsave("output_v3/figures/Senescence_scores.png",
  ggplot(long, aes(interaction(Treatment,Senescence), score, fill=Senescence)) +
    geom_boxplot(outlier.shape=NA) + geom_jitter(width=.15,size=1.5) +
    facet_wrap(~set, scales="free_y") + theme_bw() +
    theme(axis.text.x=element_text(angle=30,hjust=1)) + labs(x=NULL),
  width=9, height=3.6, dpi=300)

say("\n=== 5. GSEA ASYMMETRY DIAGNOSTIC ===")
r_gy <- results(dds, name="Treatment_GDF11_vs_Control")
r_gs <- results(dds, contrast=list(c("Treatment_GDF11_vs_Control", IX)))
for (nm in c("gdf_young","gdf_sen")) {
  r <- if (nm=="gdf_young") r_gy else r_gs
  say(sprintf("%-10s frac p<0.05 = %.4f (null 0.05)  sd(stat) = %.3f  median|LFC| = %.3f",
              nm, mean(r$pvalue<0.05,na.rm=TRUE), sd(r$stat,na.rm=TRUE),
              median(abs(r$log2FoldChange),na.rm=TRUE)))
}
png("output_v3/figures/pvalue_histograms.png",900,400,res=110); par(mfrow=c(1,2))
hist(r_gy$pvalue,breaks=50,main="GDF11 in young",xlab="p")
hist(r_gs$pvalue,breaks=50,main="GDF11 in senescent",xlab="p"); dev.off()
say("\nPatch done.")
