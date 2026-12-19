suppressPackageStartupMessages({library(DESeq2); library(GEOquery)})
setwd("/run/media/antor/MY FILES/Desktop/Research projects (own)/8. Stem cell project/SUBMISSION_v1")
counts <- read.table(gzfile("data/GSE287646_featureCounts_table.txt.gz"), header=TRUE,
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
IX <- "SenescenceSenescent.TreatmentGDF11"
out <- data.frame()
for (nm in c("unblocked","blocked")) {
  f <- if (nm=="blocked") ~ Block + Senescence + Treatment + Senescence:Treatment
       else ~ Senescence + Treatment + Senescence:Treatment
  d <- DESeq(DESeqDataSetFromMatrix(counts, cd, f))
  for (lab in c("Senescence","GDF11 proliferating","GDF11 senescent","Interaction")) {
    r <- switch(lab,
      "Senescence"          = results(d, name="Senescence_Senescent_vs_Young"),
      "GDF11 proliferating" = results(d, name="Treatment_GDF11_vs_Control"),
      "GDF11 senescent"     = results(d, contrast=list(c("Treatment_GDF11_vs_Control", IX))),
      "Interaction"         = results(d, name=IX))
    out <- rbind(out, data.frame(model=nm, contrast=lab,
      n_sig   = sum(!is.na(r$padj) & r$padj < 0.05),
      med_lfc = round(median(abs(r$log2FoldChange), na.rm=TRUE), 3),
      med_se  = round(median(r$lfcSE, na.rm=TRUE), 3)))
  }
}
print(out, row.names=FALSE)
write.csv(out, "tables/table1_model_comparison.csv", row.names=FALSE)
