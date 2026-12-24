## Check A: old (Run 2) and new code on the same synthetic data, 1,200 birds.
## Usage: Rscript check_A.R <folder with zi_h2_parallel.R and rcpp_animal_models.cpp>
suppressPackageStartupMessages({library(Rcpp); library(RcppArmadillo); library(BayesLogit); library(parallel); library(coda)})
old <- commandArgs(TRUE)[1]
sourceCpp("zi_fast.cpp"); source("zi_fast.R"); sourceCpp(file.path(old, "rcpp_animal_models.cpp"))
for (e in parse(file.path(old, "zi_h2_parallel.R")))      # model functions only; nothing is run
  if (is.call(e) && identical(e[[1]], as.name("<-")) && is.call(e[[3]]) &&
      identical(e[[3]][[1]], as.name("function")) && grepl("^fit_", deparse(e[[2]]))) eval(e)

set.seed(1); n <- 1200; nf <- 240; m <- 4000
f <- rbeta(m, 1, 1) * .8 + .1
hap <- function() matrix(rbinom(nf * m, 1, rep(f, each = nf)), nf)
H1 <- hap(); H2 <- hap()
gam <- function(p) { s <- matrix(rbinom(length(p) * m, 1, .5), length(p)) == 1; ifelse(s, H1[p, ], H2[p, ]) }
geno <- gam(rep(1:120, each = 10)) + gam(rep(121:240, each = 10))
p <- colMeans(geno) / 2; k <- p > 0 & p < 1
G <- tcrossprod(sweep(geno[, k], 2, 2 * p[k])) / (2 * sum(p[k] * (1 - p[k]))); diag(G) <- diag(G) + .01
Ginv <- chol2inv(chol(G))
bv <- as.numeric(scale(geno[, sample(m, 300)] %*% rnorm(300)))
age <- round(runif(n, 1, 10), 1); X <- cbind(1, age, rbinom(n, 1, .5)); Z <- diag(n)
Xbar <- matrix(colMeans(X), n, 3, byrow = TRUE)

run <- function(j) {
  h2 <- c(.30, .30, .10)[j$s]; zp <- c(.3, .7, .3)[j$s]; set.seed(100 + j$s)
  ah <- bv * sqrt(h2 * pi^2 / 3 / (1 - h2)); am <- bv * sqrt(h2 * .25 / (1 - h2))
  y <- rlnorm(n, X %*% c(.5, .05, .3) + am, .5); hb <- .1 * (age - mean(age)) + ah
  int <- uniroot(function(i) mean(1 - plogis(i + hb)) - zp, c(-20, 20))$root
  y[rbinom(n, 1, 1 - plogis(int + hb)) == 1] <- 0
  te <- sort(sample(n, 240)); tr <- setdiff(1:n, te); yt <- y[tr]; Xt <- X[tr, ]; Zt <- Z[tr, ]
  t0 <- proc.time()[3]; nI <- 8000; bi <- 1000
  res <- switch(j$m,
    A = { o <- fit_linear_animal_model_cv_fast(yt, Xt, Zt, Ginv, n, nI, bi); list(a = o$a_mean[te], v = c(va = mean(o$va), ve = mean(o$ve))) },
    B = { yo <- make_y_ord(yt); o <- fit_threshold_animal_model_cv_fast(yo, Xt, Zt, Ginv, n, max(yo) + 1, nI, bi); list(a = o$a_mean[te], v = c(va = mean(o$va))) },
    C = { o <- fit_hurdle_animal_model_cv_fast(yt, Xt, Zt, Ginv, n, Xbar, nI, bi)
          list(a = o$comb_mean[te], ah = o$ah_mean[te], am = o$amu_mean[te], v = c(vah = mean(o$vah), vamu = mean(o$vamu), ve = mean(o$ve))) },
    new = { o <- fit_all(y, G, X, tr, te); list(o = o, zeros = mean(y == 0),
          truth = plogis(int + ah[te]) * exp(am[te])) })
  c(res, list(sec = proc.time()[3] - t0, s = j$s, m = j$m))
}
jobs <- unlist(lapply(1:3, function(s) lapply(c("C", "A", "B", "new"), function(m) list(s = s, m = m))), FALSE)
R <- mclapply(jobs[order(sapply(jobs, `[[`, "m") != "C")], run, mc.cores = 4, mc.preschedule = FALSE)
get <- function(s, m) Filter(function(r) r$s == s && r$m == m, R)[[1]]
for (s in 1:3) {
  N <- get(s, "new"); o <- N$o; A <- get(s, "A"); B <- get(s, "B"); C <- get(s, "C")
  cat(sprintf("\nScenario %d, zeros %.2f\n", s, N$zeros))
  cat(sprintf("  r(old,new): A %.4f  B %.4f  C combined %.4f  occurrence %.4f  intensity %.4f\n",
    cor(A$a, o$A_const$a_test), cor(B$a, o$B$a_test), cor(C$a, o$C$comb), cor(C$ah, o$C$ah_test), cor(C$am, o$C$amu_test)))
  cat("  accuracy, old:", sprintf("%s %.3f", c("A","B","C"), sapply(list(A,B,C), function(r) cor(r$a, N$truth))),
      "| new:", sprintf("%s %.3f", names(o), sapply(o, function(r) cor(if (is.null(r$comb)) r$a_test else r$comb, N$truth))), "\n")
  cat("  variances old:", round(c(A$v, B$v, C$v), 3), "\n  variances new:",
      round(c(mean(o$A_const$va), mean(o$A_const$ve), mean(o$B$va), mean(o$C$vah), mean(o$C$vamu), mean(o$C$ve)), 3), "\n")
  cat("  effective sample size, new: B va", round(effectiveSize(o$B$va)), " B thresholds", round(effectiveSize(o$B$tau[, -1])),
      " C vah", round(effectiveSize(o$C$vah)), " C vamu", round(effectiveSize(o$C$vamu)), " D va", round(effectiveSize(o$D$va)), "\n")
  cat("  seconds: old A", round(A$sec), "B", round(B$sec), "C", round(C$sec), "(8,000 iterations) | new, all models", round(N$sec, 1), "(12,000)\n")
}
