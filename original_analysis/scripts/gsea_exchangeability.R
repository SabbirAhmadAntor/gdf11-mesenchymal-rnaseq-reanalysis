setwd("/run/media/antor/MY FILES/Desktop/Research projects (own)/8. Stem cell project/SUBMISSION_v1")
pg <- read.csv("tables/gsea_permutation.csv")
set.seed(7); NP <- 64
swaps <- matrix(runif(NP*8) > .5, NP, 8)
k <- rowSums(swaps)
stopifnot(nrow(pg) == NP)
cat("swap-count distribution:\n"); print(table(k))
cat("\nObserved with real labels (0 swaps): young 13, senescent 6\n")
for (arm in c("young","senescent")) {
  cat("\n---", arm, "---\n")
  print(round(tapply(pg[[arm]], k, mean), 2))
  ct <- cor.test(k, pg[[arm]], method = "spearman", exact = FALSE)
  cat(sprintf("Spearman rho = %.3f, p = %.4f\n", ct$estimate, ct$p.value))
}
