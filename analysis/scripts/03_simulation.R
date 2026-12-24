## One replicate at one heritability under one mechanism (array task), all zero levels.
## Finished scenarios are skipped, so a stopped or requeued job continues.
source("config.R"); library(ThreshGen)
jobs <- expand.grid(rep = seq_len(cfg$n_rep), mech = seq_len(nrow(cfg$mechanisms)), h2 = cfg$h2)
job <- jobs[task_id(), ]; stopifnot(!is.na(job$rep))
pop <- readRDS(file.path(prep_dir, sprintf("population_%02d.rds", job$rep)))
fold <- pop$folds[[cfg$folds]]; n <- length(fold)
h_fixed <- cfg$age_occurrence * (pop$X[, "age"] - mean(pop$X[, "age"]))
rot <- lapply(seq_len(cfg$k_folds), function(k) rotate_G(pop$G, which(fold != k), which(fold == k)))
sc <- data.frame(cfg$mechanisms[rep(job$mech, length(cfg$zeros)), ], zero = cfg$zeros, row.names = NULL)
say("START rep %d h2 %.2f %s rg %.1f, link %s: %d zero levels", job$rep, job$h2, sc$mechanism[1],
    sc$rg[1], cfg$link, nrow(sc))

score <- function(pred, truth) {
  fit <- if (sd(pred) > 0) coef(lm(truth ~ pred))[[2]] else NA
  c(r = safe_cor(pred, truth), rho = safe_cor(pred, truth, method = "spearman"), slope = fit,
    bias = mean(pred - truth), mse = mean((pred - truth)^2))
}

for (s in seq_len(nrow(sc))) {
  key <- sprintf("%s_rg%.1f_z%02.0f_h%02.0f_r%02d", sc$mechanism[s], sc$rg[s], 100 * sc$zero[s],
                 100 * job$h2, job$rep)
  file <- file.path(run_dir, "simulation", paste0(key, ".rds"))
  if (file.exists(file)) next
  id <- data.frame(mechanism = sc$mechanism[s], rg = sc$rg[s], h2 = job$h2, zero = sc$zero[s], rep = job$rep)
  d <- simulate_records(sc$mechanism[s], sc$rg[s], job$h2, sc$zero[s], pop$a1, pop$a2, pop$X, cfg$b,
                        h_fixed, pop$e, pop$u, cfg$sdlog, cfg$beta)
  res <- list(metrics = NULL, chains = NULL, waic = NULL, ppc = NULL, agree = NULL, pred = NULL)
  for (k in seq_len(cfg$k_folds)) {
    set.seed(1e7 * job$rep + 1e5 * round(100 * job$h2) + 1e3 * job$mech + 10 * s + k)
    tr <- which(fold != k); te <- which(fold == k)
    run <- function(thin) fit_all(d$y, pop$G, pop$X, tr, te, d$y_full, cfg$link, r = rot[[k]],
                                  nIter = cfg$n_iter, burnin = cfg$burnin, thin = thin, prior = cfg$prior)
    f <- run(if (k == 1) cfg$thin else 0)
    f2 <- if (k == 1) run(0)                               # second chain, for R-hat
    for (m in names(f)) {
      x <- f[[m]]; e <- score(x$exp, d$expected[te])
      res$metrics <- rbind(res$metrics, data.frame(id, fold = k, model = m,
        r_expected = e[["r"]], rho_expected = e[["rho"]], slope = e[["slope"]], bias = e[["bias"]],
        mse = e[["mse"]], r_occurrence = safe_cor(x$a_occ, d$a_occ[te]),
        r_intensity = safe_cor(x$a_int, d$a_int[te]), zero_train = mean(d$y[tr] == 0), sec = x$sec))
      res$chains <- rbind(res$chains, data.frame(id, fold = k, model = m,
        chain_summary(x$chains, f2[[m]]$chains)))
      if (k == 1) res$agree <- rbind(res$agree, data.frame(id, model = m, r_chains = safe_cor(x$exp, f2[[m]]$exp)))
      res$pred <- rbind(res$pred, data.frame(bird = te, fold = k, model = m,
        exp = signif(x$exp, 6), a_int = signif(x$a_int, 6), a_occ = signif(x$a_occ, 6)))
    }
    if (k == 1) {
      ck <- fit_checks(f, d$y[tr])
      res$waic <- data.frame(id, ck$waic); res$ppc <- data.frame(id, ck$ppc)
    }
  }
  save_atomic(res, file)
  say("%s done (%d of %d)", key, s, nrow(sc))
}
say("DONE rep %d h2 %.2f %s", job$rep, job$h2, sc$mechanism[1])
