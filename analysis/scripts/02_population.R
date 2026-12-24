## One simulated population per replicate (array task = replicate): new parents,
## new QTL and new effects. Both traits use the same QTL positions.
source("config.R")
suppressPackageStartupMessages(library(AlphaSimR))
r <- task_id(); file <- file.path(prep_dir, sprintf("population_%02d.rds", r))
if (file.exists(file)) { say("population %d exists", r); quit("no") }
set.seed(7000 + r)

f <- readRDS(file.path(prep_dir, "founders.rds"))
founders <- newMapPop(genMap = f$map, haplotypes = f$hap, inbred = FALSE, ploidy = 2L)
seg <- sapply(f$hap, ncol); rm(f)
SP <- SimParam$new(founders)
SP$nThreads <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))

## QTL per chromosome in proportion to its SNPs, at least one each
share <- (cfg$n_qtl - length(seg)) * seg / sum(seg)
nq <- 1 + floor(share)
top <- order(share - floor(share), decreasing = TRUE)[seq_len(cfg$n_qtl - sum(nq))]
nq[top] <- nq[top] + 1
stopifnot(sum(nq) == cfg$n_qtl, nq <= seg)
SP$addTraitA(nQtlPerChr = nq, mean = c(0, 0), var = c(1, 1), corA = diag(2))   # normal effects

pop <- newPop(founders, simParam = SP)
off <- randCross(pop, nCrosses = cfg$n_crosses, nProgeny = cfg$n_progeny, simParam = SP)
n <- nInd(off); a <- bv(off, simParam = SP)
family <- as.integer(factor(paste(off@mother, off@father)))

G <- matrix(0, n, n); denom <- 0; nm <- 0
for (ch in seq_along(seg)) {
  M <- pullSegSiteGeno(off, chr = ch, simParam = SP) * 1.0
  p <- colMeans(M) / 2; k <- p > 0 & p < 1
  G <- G + tcrossprod(sweep(M[, k, drop = FALSE], 2, 2 * p[k]))
  denom <- denom + 2 * sum(p * (1 - p)); nm <- nm + sum(k)
}
G <- G / denom; diag(G) <- diag(G) + 0.01  # keeps G positive definite
folds <- list(random = sample(rep_len(1:cfg$k_folds, n)),
              family = sample(rep_len(1:cfg$k_folds, max(family)))[family])
age <- round(runif(n, 1, 10), 1); sex <- rbinom(n, 1, 0.5)
save_atomic(list(G = G, a1 = a[, 1], a2 = a[, 2], family = family, folds = folds,
                 X = cbind(1, age, sex), e = rnorm(n), u = runif(n),
                 info = c(parents = length(unique(c(off@mother, off@father))), markers = nm,
                          cor_a = cor(a[, 1], a[, 2]))), file)
say("DONE population %d: %d birds, %d markers, mean diagonal of G %.3f", r, n, nm, mean(diag(G)))
