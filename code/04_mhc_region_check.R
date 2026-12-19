# 04_mhc_region_check.R
# Are the counts around VARS1 reliable? VARS1 lies in the MHC region (6p21.33). This script compares
# well-known constitutive genes inside that region with matched genes elsewhere. Run from the top folder:
#   Rscript code/04_mhc_region_check.R 2>&1 | tee results/04_mhc_region_check_log.txt
suppressPackageStartupMessages(library(org.Hs.eg.db))
DATA <- "data/GSE287646_featureCounts_table.txt.gz"
raw <- read.table(gzfile(DATA), header=TRUE, row.names=1, check.names=FALSE, sep="\t")
stopifnot(ncol(raw) == 16)
say <- function(...) cat(sprintf(...),"\n")
key  <- sub("\\..*$","",rownames(raw))
sym  <- suppressMessages(mapIds(org.Hs.eg.db, key, "SYMBOL","ENSEMBL", multiVals="first"))
band <- suppressMessages(mapIds(org.Hs.eg.db, key, "MAP","ENSEMBL", multiVals="first"))
keep <- rowSums(raw>=10)>=4
lib  <- colSums(raw[keep,])                       # same library totals as the other scripts
cpm  <- t(t(as.matrix(raw))/lib)*1e6
row_of <- function(g) which(sym==g & !grepl("_PAR_Y", rownames(raw)))[1]
show <- function(gs) for (g in gs) { i <- row_of(g)
  if (is.na(i)) { say("%-8s not in the annotation", g); next }
  say("%-8s %-16s reads per library %6d to %6d | median CPM %8.2f | raw counts: %s", g, band[i], min(raw[i,]), max(raw[i,]),
      median(cpm[i,]), paste(as.integer(raw[i,]), collapse=" ")) }

say("=== 1. Ribosomal protein genes: RPS18 is inside the MHC region, the others are elsewhere ===")
show(c("RPS18","RPS3","RPS6","RPL13","RPS12"))
say("\n=== 2. Tubulin genes: TUBB is inside the MHC region ===")
show(c("TUBB","TUBB4B","TUBA1B"))
say("\n=== 3. Other constitutive genes inside the MHC region ===")
show(c("DDX39B","CLIC1","CSNK2B","LSM2","HSPA1A","HSPA1B","NEU1","EHMT2","TAPBP","SLC39A7","ABCF1","FLOT1","VARS2"))
say("\n=== 4. Polymorphic HLA class I genes in the same region keep their reads ===")
show(c("HLA-A","HLA-B","HLA-C"))
say("\n=== 5. Single-library spikes among the residual counts in the region ===")
show(c("BAG6","GNL1"))
say("\n=== 6. VARS1 against the other cytoplasmic aminoacyl-tRNA synthetases ===")
ars <- c("IARS1","LARS1","MARS1","AARS1","CARS1","EPRS1","GARS1","HARS1","KARS1","NARS1","QARS1","RARS1","SARS1","TARS1","WARS1","YARS1","DARS1","FARSA","FARSB")
show("VARS1")
med <- sapply(ars, function(g) median(cpm[row_of(g),]))
say("the 19 other synthetases: median CPM from %.1f (%s) to %.1f (%s)", min(med), names(which.min(med)), max(med), names(which.max(med)))
v <- cpm[row_of("VARS1"),]
say("VARS1 median CPM %.2f, which is %.0f-fold below the lowest of the others", median(v), min(med)/median(v))
hi <- order(-as.numeric(raw[row_of("VARS1"),]))[1:3]
say("VARS1 in its three highest libraries (%s): %.1f to %.1f CPM, still %.1f-fold or more below the lowest of the others",
    paste(sort(hi), collapse=", "), min(v[hi]), max(v[hi]), min(med)/max(v[hi]))

say("\n=== 7. A second region with alternate haplotype sequences in GRCh38 (17q21.31) ===")
show(c("KANSL1","MAPT","NSF","ARL17A","ARL17B","PLEKHM1","CRHR1","LRRC37A"))
say("\n=== 8. Share of annotated genes passing the expression filter, by chromosome band on 6p ===")
is6p <- !is.na(band) & grepl("^6p2[12]", band); bb <- sub("^(6p2[12]\\.[0-9]).*$","\\1", band[is6p])
for (b in sort(unique(bb))) { k <- which(is6p)[bb==b]; say("%-7s genes %4d | passing the filter %5.1f%%", b, length(k), 100*mean(keep[k])) }
k <- which(!is.na(band)); say("all bands genes %5d | passing the filter %5.1f%%", length(k), 100*mean(keep[k]))
