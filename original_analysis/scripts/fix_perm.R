x <- readLines("run_figures_v4.R")
x <- sub('nsig <- function\\(rank\\) \\{ set.seed\\(1\\)', 'nsig <- function(rank) {', x)
x <- sub('set.seed\\(7\\); NP <- 64', 'set.seed(7); NP <- 64\nswaps <- matrix(runif(NP*8)>.5, NP, 8)', x)
x <- sub('for \\(k in seq_along\\(strata\\)\\) if \\(runif\\(1\\)>\\.5\\) tp\\[strata\\[\\[k\\]\\]\\] <- rev\\(tp\\[strata\\[\\[k\\]\\]\\]\\)\n  f <- vfit',
         'for (k in seq_along(strata)) if (swaps[i,k]) tp[strata[[k]]] <- rev(tp[strata[[k]]])\n  f <- vfit', x)
writeLines(x, "run_figures_v4.R")
