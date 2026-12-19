# 02_gene_sets_and_pathway.R
# Senescence markers and gene-set scores (Section III-A, Fig. 2), pathway expression (Table III),
# SMAD targets, follistatin and the aminoacyl-tRNA synthetase check. Run from the top folder:
#   Rscript code/02_gene_sets_and_pathway.R 2>&1 | tee results/02_gene_sets_and_pathway_log.txt
suppressPackageStartupMessages({library(DESeq2); library(org.Hs.eg.db)})
DATA <- "data/GSE287646_featureCounts_table.txt.gz"
dir.create("results", showWarnings=FALSE)
raw <- read.table(gzfile(DATA), header=TRUE, row.names=1, check.names=FALSE, sep="\t")
cd <- data.frame(row.names=colnames(raw),
  Sen=factor(rep(c("Young","Young","Senescent","Senescent"),4), levels=c("Young","Senescent")),
  Trt=factor(rep(c("Control","GDF11"),8), levels=c("Control","GDF11")),
  Blk=factor(paste0("b",rep(1:4,each=4))))
say <- function(...) cat(sprintf(...),"\n")
f <- raw[rowSums(raw>=10)>=4,]
dds <- DESeq(DESeqDataSetFromMatrix(f,cd,~Blk+Sen+Trt+Sen:Trt),quiet=TRUE)
IX <- "SenSenescent.TrtGDF11"
key <- sub("\\..*$","",rownames(dds))
sym <- suppressMessages(mapIds(org.Hs.eg.db, key, "SYMBOL","ENSEMBL", multiVals="first"))
cnt <- counts(dds); cpm <- t(t(cnt)/colSums(cnt))*1e6; mu <- rowMeans(cpm); pct <- 100*rank(mu)/length(mu)
s <- cd$Sen=="Senescent"
rsen <- results(dds,name="Sen_Senescent_vs_Young")
rprol <- results(dds,name="Trt_GDF11_vs_Control")
rgsen <- results(dds,contrast=list(c("Trt_GDF11_vs_Control",IX)))

say("=== 1. Senescence markers, CPM (Section III-A) ===")
for (g in c("CDKN1A","LMNB1","MKI67","IL6","CXCL8","MMP3","CDKN2A")) { i <- which(sym==g)[1]
  say("%-7s proliferating %7.1f | senescent %7.1f | senescence LFC %+.2f, adjusted p %.2g | senescent by block: %s", g, mean(cpm[i,!s]), mean(cpm[i,s]),
      rsen$log2FoldChange[i], rsen$padj[i], paste(sprintf("b%d %.0f",1:4,tapply(cpm[i,s], cd$Blk[s], mean)),collapse="  ")) }

say("\n=== 2. Senescence gene-set scores (Section III-A, Fig. 2) ===")
gs <- read.delim("gene_sets/senescence_gene_sets.tsv", stringsAsFactors=FALSE)
Z <- t(scale(t(assay(vst(dds, blind=FALSE)))))
out <- data.frame(sample=colnames(Z), cd)
for (w in unique(gs$gene_set)) {
  g <- gs$gene_symbol[gs$gene_set==w]; idx <- which(sym %in% g); sc <- colMeans(Z[idx,,drop=FALSE]); out[[w]] <- sc
  say("%-22s set %3d genes, %3d used | all samples: senescent %+.3f, proliferating %+.3f, Welch p %.3g | GDF11 within senescent, Welch p %.3g",
      w, length(g), length(idx), mean(sc[s]), mean(sc[!s]), t.test(sc[s], sc[!s])$p.value,
      t.test(sc[s & cd$Trt=="GDF11"], sc[s & cd$Trt=="Control"])$p.value)
}
write.csv(out, "results/senescence_scores.csv", row.names=FALSE)

say("\n=== 3. Pathway expression (Table III). CPM = mean over 16 libraries; percentile among %d genes; median CPM %.1f ===", nrow(f), median(mu))
for (g in c("ACVR2A","ACVR2B","ACVR1B","TGFBR1","SMAD2","SMAD3","SMAD4","GDF11","FST","FSTL3")) { i <- which(sym==g)[1]
  say("%-7s CPM %6.1f | percentile %4.1f | proliferating %6.1f, senescent %6.1f | senescence LFC %+.2f, adjusted p %.2g",
      g, mu[i], pct[i], mean(cpm[i,!s]), mean(cpm[i,s]), rsen$log2FoldChange[i], rsen$padj[i]) }

say("\n=== 4. Canonical SMAD targets under GDF11 ===")
for (g in c("SERPINE1","SMAD7","SKIL","PMEPA1","JUNB","CDKN2B")) { i <- which(sym==g)[1]
  say("%-8s proliferating: LFC %+.2f, p %.2f | senescent: LFC %+.2f, p %.2f", g, rprol$log2FoldChange[i], rprol$pvalue[i], rgsen$log2FoldChange[i], rgsen$pvalue[i]) }

say("\n=== 5. Aminoacyl-tRNA synthetases and ATF4 targets, GDF11 in proliferating cells ===")
ars <- c("IARS1","LARS1","MARS1","AARS1","CARS1","EPRS1","GARS1","HARS1","KARS1","NARS1","QARS1","RARS1","SARS1","TARS1","WARS1","YARS1","DARS1","FARSA","FARSB")
v <- rprol$log2FoldChange[match(ars,sym)]
say("%d other cytoplasmic synthetases: LFC range %+.2f to %+.2f, smallest adjusted p %.3f", sum(!is.na(v)), min(v), max(v), min(rprol$padj[match(ars,sym)]))
for (g in c("VARS1","VARS2","ATF4","DDIT3","ASNS","TRIB3")) { i <- which(sym==g)[1]
  if (is.na(i)) say("%-6s not in the filtered gene set (undetected)", g) else say("%-6s LFC %+.2f, p %.2g", g, rprol$log2FoldChange[i], rprol$pvalue[i]) }
say("\nwrote results/senescence_scores.csv")
