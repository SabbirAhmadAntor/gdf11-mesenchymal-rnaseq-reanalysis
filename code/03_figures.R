# 03_figures.R
# Draws the four figures of the paper at column width (3.38 in) and 600 dpi.
# Run after 02_gene_sets_and_pathway.R, from the top folder of this deposit:
#   Rscript code/03_figures.R
suppressPackageStartupMessages({library(DESeq2); library(ggplot2); library(gridExtra); library(grid)})
DATA <- "data/GSE287646_featureCounts_table.txt.gz"
dir.create("figures", showWarnings=FALSE)
raw <- read.table(gzfile(DATA), header=TRUE, row.names=1, check.names=FALSE, sep="\t")
cd <- data.frame(row.names=colnames(raw),
  Sen=factor(rep(c("Young","Young","Senescent","Senescent"),4), levels=c("Young","Senescent")),
  Trt=factor(rep(c("Control","GDF11"),8), levels=c("Control","GDF11")),
  Blk=factor(paste0("b",rep(1:4,each=4))))
f <- raw[rowSums(raw>=10)>=4,]
dds <- DESeq(DESeqDataSetFromMatrix(f,cd,~Blk+Sen+Trt+Sen:Trt),quiet=TRUE)
IX <- "SenSenescent.TrtGDF11"
rsen <- results(dds,name="Sen_Senescent_vs_Young")
rprol <- results(dds,name="Trt_GDF11_vs_Control")
rgsen <- results(dds,contrast=list(c("Trt_GDF11_vs_Control",IX)))

W <- 3.38; DPI <- 600; FAM <- "Liberation Sans"   # falls back to the default sans font if not installed
th <- theme_bw(base_size=8, base_family=FAM) + theme(panel.grid.minor=element_blank(), panel.grid.major=element_line(linewidth=.25, colour="grey90"),
  axis.text=element_text(size=7.5, colour="black"), axis.title=element_text(size=8), legend.text=element_text(size=7.5),
  legend.title=element_text(size=8), strip.text=element_text(size=8), strip.background=element_rect(fill="grey92", linewidth=.3),
  legend.key.size=unit(9,"pt"), legend.margin=margin(0,0,0,0), legend.box.margin=margin(-4,0,0,0), plot.margin=margin(3,5,2,3),
  plot.title=element_text(size=9, face="bold", margin=margin(0,0,2,0)))
dev <- function(file, h) png(file, width=W, height=h, units="in", res=DPI, type="cairo", family=FAM)
colS <- c("Proliferating"="#1F6FB5", "Senescent"="#E0801A")

## Fig. 1: principal component analysis
pc <- plotPCA(vst(dds, blind=FALSE), intgroup=c("Sen","Trt","Blk"), returnData=TRUE); pv <- 100*attr(pc,"percentVar")
cat(sprintf("PCA: PC1 %.1f%%, PC2 %.1f%% of variance\n", pv[1], pv[2]))
pc$Condition <- factor(paste0(ifelse(pc$Sen=="Young","Proliferating","Senescent"), ifelse(pc$Trt=="GDF11"," + GDF11","")),
   levels=c("Proliferating","Proliferating + GDF11","Senescent","Senescent + GDF11"))
pc$Block <- factor(sub("b","",pc$Blk))
colC <- c("Proliferating"="#1F6FB5","Proliferating + GDF11"="#7FB8E6","Senescent"="#E0801A","Senescent + GDF11"="#F2B872")
ax <- labs(x=sprintf("PC1 (%.0f%% of variance)", pv[1]), y=sprintf("PC2 (%.0f%%)", pv[2]))
pA <- ggplot(pc, aes(PC1,PC2,fill=Condition)) + geom_point(shape=21,size=2.2,stroke=.3,colour="black") + scale_fill_manual(values=colC,name=NULL) +
  ax + ggtitle("A") + th + theme(legend.position="bottom") + guides(fill=guide_legend(ncol=1, override.aes=list(size=2.4)))
colB <- c("1"="#D62728","2"="#2CA02C","3"="#9467BD","4"="#8C564B")
pB <- ggplot(pc, aes(PC1,PC2,fill=Block,shape=Block)) + geom_point(size=2.2,stroke=.3,colour="black") +
  scale_fill_manual(values=colB,name="Block",labels=paste("Block",1:4)) +
  scale_shape_manual(values=c("1"=21,"2"=22,"3"=24,"4"=23),name="Block",labels=paste("Block",1:4)) + ax + ggtitle("B") + th +
  theme(legend.position="bottom", legend.title=element_blank()) + guides(fill=guide_legend(ncol=1), shape=guide_legend(ncol=1))
dev("figures/Fig1_PCA.png", 2.3); grid.arrange(pA,pB,ncol=2); invisible(dev.off())

## Fig. 2: senescence gene-set scores
sc <- read.csv("results/senescence_scores.csv")
nm <- c(SAUL_SEN_MAYO="SenMayo", FRIDMAN_SENESCENCE_UP="Fridman up", FRIDMAN_SENESCENCE_DN="Fridman down")
long <- do.call(rbind, lapply(names(nm), function(k) data.frame(set=nm[[k]], score=sc[[k]], Sen=sc$Sen, Trt=sc$Trt)))
long$set <- factor(long$set, levels=nm)
long$State <- ifelse(long$Sen=="Young","Proliferating","Senescent")
long$grp <- factor(paste0(ifelse(long$Sen=="Young","Prol.","Sen."), "\n", ifelse(long$Trt=="GDF11","GDF11","Ctrl")),
                   levels=c("Prol.\nCtrl","Prol.\nGDF11","Sen.\nCtrl","Sen.\nGDF11"))
mu <- aggregate(score~set+grp+State, long, mean)
p2 <- ggplot(long, aes(grp, score)) + geom_hline(yintercept=0, linewidth=.25, colour="grey60") +
  geom_errorbar(data=mu, aes(ymin=score,ymax=score,colour=State), width=.7, linewidth=.7) +
  geom_point(aes(fill=State), shape=21, size=1.6, stroke=.25, colour="black", position=position_jitter(width=.13,height=0,seed=3)) +
  facet_wrap(~set, nrow=1) + scale_fill_manual(values=colS,name=NULL) + scale_colour_manual(values=colS,guide="none") +
  labs(x=NULL, y="Mean z-score") + th + theme(legend.position="bottom", axis.text.x=element_text(size=6.2, lineheight=.9), panel.spacing=unit(4,"pt")) +
  guides(fill=guide_legend(override.aes=list(size=2.4)))
dev("figures/Fig2_SenescenceScores.png", 2.15); print(p2); invisible(dev.off())

## Fig. 3: p-value distributions and post hoc sensitivity bound
z <- qnorm(.975)+qnorm(.8)
d <- data.frame(baseMean=rprol$baseMean, p_prol=rprol$pvalue, p_sen=rgsen$pvalue, mde_prol=z*rprol$lfcSE)
h <- rbind(data.frame(arm="GDF11, proliferating cells", p=d$p_prol), data.frame(arm="GDF11, senescent cells", p=d$p_sen))
p3a <- ggplot(h, aes(p)) + geom_histogram(breaks=seq(0,1,.05), fill="#5B8DB8", colour="white", linewidth=.2) +
  geom_hline(yintercept=nrow(d)/20, linetype="dashed", linewidth=.35, colour="#B22222") + facet_wrap(~arm, nrow=1) +
  scale_x_continuous(breaks=c(0,.5,1), labels=c("0","0.5","1")) + labs(x="Nominal p-value", y="Genes") + ggtitle("A") + th + theme(panel.spacing=unit(6,"pt"))
med <- median(d$mde_prol)
p3b <- ggplot(d, aes(baseMean, mde_prol)) + geom_point(size=.25, alpha=.18, colour="#1B3A57", stroke=0) +
  geom_hline(yintercept=med, linetype="dashed", linewidth=.4, colour="#B22222") +
  annotate("text", x=max(d$baseMean), y=med+.33, label=sprintf("median %.2f", med), hjust=1, size=2.6, colour="#B22222") +
  scale_x_log10(breaks=c(10,100,1e3,1e4,1e5,1e6), labels=c("10","100","1,000","10,000","100,000","1,000,000")) +
  scale_y_continuous(breaks=0:6) +
  labs(x="Mean normalized count", y=expression("Detectable "*log[2]*" fold change")) + ggtitle("B") + th + theme(axis.text.x=element_text(size=6.8))
dev("figures/Fig3_GDF11_null.png", 3.3); grid.arrange(p3a,p3b,ncol=1,heights=c(1,1.15)); invisible(dev.off())

## Fig. 4: volcano plots on common axes
rl <- list("Senescence"=rsen, "GDF11, proliferating"=rprol, "GDF11, senescent"=rgsen); CAP <- 40
v <- do.call(rbind, lapply(names(rl), function(n) { r <- rl[[n]]
  data.frame(panel=n, gene=sub("\\..*$","",rownames(r)), lfc=r$log2FoldChange, y=pmin(-log10(r$pvalue), CAP), sig=!is.na(r$padj) & r$padj<0.05) }))
v$panel <- factor(v$panel, levels=names(rl)); v$cls <- ifelse(!v$sig, "ns", ifelse(v$lfc>0, "up", "down"))
lab <- data.frame(panel=factor(names(rl), levels=names(rl)),
                  txt=sapply(names(rl), function(n) { k <- sum(v$sig[v$panel==n]); paste(format(k, big.mark=","), ifelse(k==1,"gene","genes")) }))
vv <- v[v$gene=="ENSG00000204394" & v$panel=="GDF11, proliferating",]
p4 <- ggplot(v, aes(lfc, y)) +
  geom_point(data=v[v$cls=="ns",], colour="grey60", size=.25, alpha=.35, stroke=0) +
  geom_point(data=v[v$cls!="ns",], aes(colour=cls), size=.25, alpha=.35, stroke=0) +
  geom_point(data=vv, shape=21, size=1.8, stroke=.4, colour="black", fill=NA) +
  geom_text(data=vv, aes(label="VARS1"), hjust=1.25, vjust=.4, size=2.4, family=FAM) +
  geom_text(data=lab, aes(x=-Inf, y=46.5, label=txt), hjust=-.08, size=2.5, family=FAM, inherit.aes=FALSE) +
  scale_colour_manual(values=c(up="#C0392B", down="#1F6FB5")) + facet_wrap(~panel, nrow=1) +
  scale_y_continuous(limits=c(0,CAP+10), breaks=seq(0,40,10), expand=expansion(mult=c(.01,0))) +
  labs(x=expression(log[2]*" fold change"), y=expression(-log[10]*" p")) + th +
  theme(strip.text=element_text(size=6.7), legend.position="none", panel.spacing=unit(5,"pt"))
dev("figures/Fig4_Volcano.png", 1.9); print(p4); invisible(dev.off())
cat("wrote figures/Fig1_PCA.png, Fig2_SenescenceScores.png, Fig3_GDF11_null.png, Fig4_Volcano.png\n")
