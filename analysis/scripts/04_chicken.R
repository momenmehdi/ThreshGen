## One trait of the chicken data (array task). Finished settings are skipped.
source("config.R"); library(ThreshGen)
trait <- cfg$traits[task_id()]; stopifnot(!is.na(trait))
ch <- readRDS(file.path(prep_dir, "chicken.rds"))
use <- which(!is.na(ch$pheno[[trait]]))
y0 <- ch$pheno[[trait]][use]; sex <- ch$birds$sex[use]; G <- ch$G[use, use]; Q <- ch$Q[use, ]
hatch <- ch$birds$hatch[use]; n <- length(use)
stopifnot(y0 > 0)
X <- if (all(!is.na(hatch)) && length(unique(hatch)) > 1) model.matrix(~ sex + factor(hatch)) else model.matrix(~ sex)
say("START %s: %d birds, link %s", trait, n, cfg$link)
fit <- function(...) fit_all(..., link = cfg$link, grp = sex, nIter = cfg$n_iter, burnin = cfg$burnin,
                               prior = cfg$prior)

## ---- heritability from all complete records, two chains ----
file <- file.path(run_dir, "chicken", paste0(trait, "_h2.rds"))
if (!file.exists(file)) {
  set.seed(11); r <- rotate_G(G, 1:n, 1:n)
  one <- function() {
    f <- fast_linear(r$W, r$lam, X, log(y0), r$M, r$cv, colMeans(X), cfg$n_iter, cfg$burnin,
                     S = if (cfg$prior == "data") prior_scale(log(y0), X) else 1)
    va <- f$va[, 1]; ve <- f$ve[, 1]
    cbind(va = va, ve = ve, h2 = va * r$dbar / (va * r$dbar + ve))
  }
  save_atomic(data.frame(trait = trait, chain_summary(one(), one())), file)
}

sc <- expand.grid(rep = seq_len(cfg$n_rep_chicken), zero = cfg$zeros_chicken,
                  mechanism = c("separate", "tail", "threshold"), beta = cfg$beta, stringsAsFactors = FALSE)
if (trait %in% cfg$beta_traits)
  sc <- rbind(sc, expand.grid(rep = seq_len(cfg$n_rep_chicken), zero = cfg$zeros_chicken,
                              mechanism = "tail", beta = cfg$beta_other, stringsAsFactors = FALSE))

for (s in seq_len(nrow(sc))) {
  v <- sc[s, ]
  key <- sprintf("%s_%s_b%.1f_z%02.0f_r%d", trait, v$mechanism, v$beta, 100 * v$zero, v$rep)
  file <- file.path(run_dir, "chicken", paste0(key, ".rds"))
  if (file.exists(file)) next
  ## folds depend only on the replicate, so every setting shares them
  set.seed(1000 + v$rep)
  fold <- ave(seq_len(n), sex, FUN = function(i) sample(rep_len(1:cfg$k_folds, length(i))))
  ## a new simulated occurrence trait in every replicate, unrelated to the record
  a_occ <- scale_to_h2(as.numeric(Q %*% rnorm(ncol(Q))), cfg$h2_occurrence, pi^2 / 3)
  set.seed(5000 + 100 * v$rep + round(100 * v$zero))
  y <- add_zeros(y0, v$zero, v$mechanism, sex, v$beta, a_occ)
  id <- data.frame(trait = trait, mechanism = v$mechanism, beta = v$beta, zero = v$zero, rep = v$rep)
  res <- list(metrics = NULL, chains = NULL, waic = NULL, ppc = NULL)
  for (k in seq_len(cfg$k_folds)) {
    set.seed(1e6 * v$rep + 1e3 * s + k)
    tr <- which(fold != k); te <- which(fold == k)
    run <- function(thin) fit(y, G, X, tr, te, y0, thin = thin, constants = cfg$constants * min(y[tr][y[tr] > 0]),
                              indicator = TRUE)
    f <- run(if (k == 1) cfg$thin else 0)
    f2 <- if (k == 1 && v$rep == 1) run(0)
    adj <- y0[te] - tapply(y0[tr], sex[tr], mean)[sex[te]]        # records corrected for sex
    for (m in names(f)) {
      x <- f[[m]]
      res$metrics <- rbind(res$metrics, data.frame(id, fold = k, model = m,
        r_within = within_class(safe_cor, x$exp, y0[te], sex[te]),       # main measure
        rho_within = within_class(function(p, t) safe_cor(p, t, method = "spearman"), x$exp, y0[te], sex[te]),
        top20_within = within_class(top_overlap, x$exp, y0[te], sex[te]),
        r_adjusted = safe_cor(x$exp, adj), r_raw = safe_cor(x$exp, y0[te]),
        r_zero_record = within_class(safe_cor, x$exp, y[te], sex[te]),   # the record with zeros
        r_occurrence = if (v$mechanism == "separate") safe_cor(x$a_occ, a_occ[te]) else NA,
        n_train = length(tr), n_test = length(te), zero_train = mean(y[tr] == 0), sec = x$sec))
      res$chains <- rbind(res$chains, data.frame(id, fold = k, model = m, chain_summary(x$chains, f2[[m]]$chains)))
    }
    if (k == 1) {
      ck <- fit_checks(f, y[tr])
      res$waic <- data.frame(id, ck$waic); res$ppc <- data.frame(id, ck$ppc)
    }
  }
  save_atomic(res, file)
  say("%s done (%d of %d)", key, s, nrow(sc))
}
say("DONE %s", trait)
