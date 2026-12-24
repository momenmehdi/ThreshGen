## Collects whatever has finished into tables, compares the models and reports
## convergence. Safe to run at any time. Prints Check B for the trial run.
source("config.R")
tab <- file.path(run_dir, "tables")
put <- function(d, name) { write.csv(d, file.path(tab, name), row.names = FALSE); say("wrote %s (%d rows)", name, nrow(d)) }
read_all <- function(dir) {
  f <- list.files(file.path(run_dir, dir), "_r[0-9]+\\.rds$", full.names = TRUE)
  parts <- c("metrics", "chains", "waic", "ppc", "agree")   # predictions stay on disk
  x <- lapply(f, function(i) readRDS(i)[parts])
  sapply(parts, function(k) do.call(rbind, lapply(x, `[[`, k)), simplify = FALSE)
}
agg <- function(d, by, vars, f) aggregate(d[vars], d[by], f)
verdict <- function(lo, hi, est, d) ifelse(is.na(lo), NA, ifelse(lo > 0 & est >= d, "higher",
  ifelse(hi < 0 & est <= -d, "lower", ifelse(lo > -d & hi < d, "practical tie", "unresolved"))))
main <- c("A_const", "A_floor", "A_missing", "B", "C", "D", "complete")
pairs_of <- function(models) { p <- t(combn(models, 2)); data.frame(m1 = p[, 2], m2 = p[, 1]) }

converge <- function(ch, by) {
  ch <- ch[!is.na(ch$rhat), ]
  do.call(rbind, lapply(split(ch, ch[c(by, "parameter")], drop = TRUE), function(d) data.frame(
    d[1, c(by, "parameter")], n = nrow(d), median_rhat = median(d$rhat), max_rhat = max(d$rhat),
    share_rhat_below_1.05 = mean(d$rhat < 1.05), median_ess = median(d$ess), min_ess = min(d$ess),
    row.names = NULL)))
}

## ============================ simulation ============================
sim <- read_all("simulation")
if (!is.null(sim$metrics)) {
  key <- c("mechanism", "rg", "h2", "zero")
  measures <- c("r_expected", "rho_expected", "r_occurrence", "r_intensity", "slope", "bias", "mse")
  m <- sim$metrics
  grid <- merge(merge(cfg$mechanisms, data.frame(h2 = cfg$h2)), data.frame(zero = cfg$zeros))
  got <- unique(m[c(key, "rep")])
  say("simulation: %d of %d scenario replicates finished", nrow(got), nrow(grid) * cfg$n_rep)

  byrep <- agg(m, c(key, "rep", "model"), c(measures, "sec"), mean)      # mean of the folds
  se <- function(v) sd(v) / sqrt(length(v))
  s1 <- agg(byrep, c(key, "model"), measures, mean)
  s2 <- agg(byrep, c(key, "model"), measures, sd); s3 <- agg(byrep, c(key, "model"), measures, se)
  names(s2)[-(1:5)] <- paste0(measures, "_sd"); names(s3)[-(1:5)] <- paste0(measures, "_se")
  reps <- aggregate(list(n_rep = byrep$rep), byrep[c(key, "model")], length)
  summ <- Reduce(function(a, b) merge(a, b, by = c(key, "model")), list(reps, s1, s2, s3))
  put(summ[do.call(order, summ[c(key, "model")]), ], "simulation_summary.csv")
  put(byrep, "simulation_by_replicate.csv")

  ## paired differences: the replicate is the unit of replication
  cmp <- do.call(rbind, lapply(c("r_expected", "rho_expected", "r_occurrence", "r_intensity"), function(v) {
    w <- reshape(byrep[c(key, "rep", "model", v)], idvar = c(key, "rep"), timevar = "model", direction = "wide")
    names(w) <- sub(paste0("^", v, "\\."), "", names(w))
    do.call(rbind, lapply(split(w, w[key], drop = TRUE), function(g) {
      do.call(rbind, lapply(seq_len(nrow(p <- pairs_of(intersect(main, names(w))))), function(i) {
        d <- g[[p$m1[i]]] - g[[p$m2[i]]]; d <- d[!is.na(d)]; n <- length(d)
        half <- if (n > 1) qt(.975, n - 1) * sd(d) / sqrt(n) else NA
        data.frame(g[1, key], measure = v, model = p$m1[i], minus = p$m2[i], n_rep = n, difference = mean(d),
                   lower = mean(d) - half, upper = mean(d) + half, se = half / qt(.975, max(n - 1, 1)),
                   verdict = verdict(mean(d) - half, mean(d) + half, mean(d), cfg$practical), row.names = NULL)
      }))
    }))
  }))
  put(cmp, "simulation_comparisons.csv")
  put(converge(sim$chains, c("model")), "simulation_convergence.csv")
  hs <- sim$chains[grepl("^h2", sim$chains$parameter), ]
  put(agg(hs, c(key, "model", "parameter"), c("mean", "sd"), mean), "simulation_heritability.csv")
  put(agg(sim$agree, c(key, "model"), "r_chains", mean), "simulation_chain_agreement.csv")
  put(agg(sim$ppc, c(key, "model", "statistic"), c("observed", "predicted", "p_value"), mean), "simulation_ppc.csv")
  w <- reshape(sim$waic[c(key, "rep", "model", "waic")], idvar = c(key, "rep"), timevar = "model", direction = "wide")
  w$hurdle_preferred <- w$waic.C < w$waic.D; w$waic_C_minus_D <- w$waic.C - w$waic.D
  put(agg(w, key, c("waic_C_minus_D", "hurdle_preferred"), mean), "simulation_waic.csv")
  put(agg(m, "model", "sec", median), "simulation_seconds.csv")

  ## ---- Check B ----
  c1 <- sim$chains[!is.na(sim$chains$rhat) & sim$chains$model %in% main, ]
  e1 <- cmp[cmp$measure == "r_expected" & "A_const" == cmp$minus & cmp$model %in% c("B", "C", "D"), ]
  cat("\n---- CHECK B ----\n")
  cat(sprintf("variances and thresholds with R-hat below 1.05: %.1f%% (want 95%% or more)\n", 100 * mean(c1$rhat < 1.05)))
  cat(sprintf("effective sample size: median %.0f, 5%% quantile %.0f (want 100 or more)\n", median(c1$ess), quantile(c1$ess, .05)))
  cat(sprintf("predictions of two chains correlate at least %.3f in 95%% of fits (want 0.99)\n", quantile(sim$agree$r_chains[sim$agree$model %in% main], .05, na.rm = TRUE)))
  cat(sprintf("standard error of B, C and D minus A: median %.4f, largest %.4f (want 0.01 or less)\n\n", median(e1$se), max(e1$se)))

  miss <- merge(merge(grid, data.frame(rep = seq_len(cfg$n_rep))), cbind(got, ok = TRUE), all.x = TRUE)
  miss <- miss[is.na(miss$ok), ]
  if (nrow(miss)) {
    mi <- match(paste(miss$mechanism, miss$rg), paste(cfg$mechanisms$mechanism, cfg$mechanisms$rg))
    id <- miss$rep + cfg$n_rep * (mi - 1) + cfg$n_rep * nrow(cfg$mechanisms) * (match(miss$h2, cfg$h2) - 1)
    id <- sort(unique(id)); b <- cumsum(c(1, diff(id) != 1))
    rng <- tapply(id, b, function(v) if (length(v) > 1) paste(range(v), collapse = "-") else as.character(v))
    writeLines(paste(rng, collapse = ","), file.path(run_dir, "missing_tasks.txt"))
    say("array tasks not finished are listed in %s", file.path(run_dir, "missing_tasks.txt"))
  } else unlink(file.path(run_dir, "missing_tasks.txt"))
}

## ============================ chicken data ============================
chf <- file.path(prep_dir, "chicken.rds")
if (file.exists(chf)) {                                     # descriptive table by sex
  ch <- readRDS(chf)
  desc <- do.call(rbind, lapply(cfg$traits, function(t) do.call(rbind, lapply(c("F", "M", "all"), function(g) {
    y <- ch$pheno[[t]][if (g == "all") TRUE else ch$birds$sex == g]; y <- y[!is.na(y)]
    data.frame(trait = t, sex = g, n = length(y), mean = mean(y), sd = sd(y), cv = sd(y) / mean(y), min = min(y), max = max(y))
  }))))
  put(desc, "chicken_descriptive.csv")
}
chk <- read_all("chicken")
if (!is.null(chk$metrics)) {
  key <- c("trait", "mechanism", "beta", "zero")
  measures <- c("r_within", "rho_within", "top20_within", "r_adjusted", "r_raw", "r_zero_record", "r_occurrence")
  m <- chk$metrics
  h <- do.call(rbind, lapply(list.files(file.path(run_dir, "chicken"), "_h2\\.rds$", full.names = TRUE), readRDS))
  put(h, "chicken_heritability.csv")
  h2 <- with(h[h$parameter == "h2", ], setNames(mean, trait))
  s1 <- agg(m, c(key, "model"), measures, mean)
  s2 <- agg(m, c(key, "model"), measures, sd); names(s2)[-(1:5)] <- paste0(measures, "_sd_folds")
  s1 <- merge(s1, s2, by = c(key, "model"))
  s1$accuracy <- s1$r_within / sqrt(h2[s1$trait])            # predictive ability / h
  put(s1[do.call(order, s1[c(key, "model")]), ], "chicken_summary.csv")

  ## paired differences over folds and replicates, corrected resampled t-test
  ## (Nadeau and Bengio 2003): training sets overlap, so the variance is inflated
  models <- unique(m$model); models <- c(intersect(main, models), setdiff(models, main))
  cmp <- do.call(rbind, lapply(c("r_within", "rho_within", "r_zero_record"), function(v) {
    w <- reshape(m[c(key, "rep", "fold", "model", v)], idvar = c(key, "rep", "fold"), timevar = "model", direction = "wide")
    names(w) <- sub(paste0("^", v, "\\."), "", names(w))
    ratio <- mean(m$n_test / m$n_train)
    do.call(rbind, lapply(split(w, w[key], drop = TRUE), function(g) {
      do.call(rbind, lapply(seq_len(nrow(p <- pairs_of(models))), function(i) {
        d <- g[[p$m1[i]]] - g[[p$m2[i]]]; d <- d[!is.na(d)]; J <- length(d)
        half <- if (J > 1) qt(.975, J - 1) * sqrt((1 / J + ratio) * var(d)) else NA
        data.frame(g[1, key], measure = v, model = p$m1[i], minus = p$m2[i], n = J, difference = mean(d),
                   lower = mean(d) - half, upper = mean(d) + half,
                   verdict = verdict(mean(d) - half, mean(d) + half, mean(d), cfg$practical), row.names = NULL)
      }))
    }))
  }))
  put(cmp, "chicken_comparisons.csv")
  put(converge(chk$chains, "model"), "chicken_convergence.csv")
  put(agg(chk$ppc, c(key, "model", "statistic"), c("observed", "predicted", "p_value"), mean), "chicken_ppc.csv")
  w <- reshape(chk$waic[c(key, "rep", "model", "waic")], idvar = c(key, "rep"), timevar = "model", direction = "wide")
  w$hurdle_preferred <- w$waic.C < w$waic.D; w$waic_C_minus_D <- w$waic.C - w$waic.D
  put(agg(w, key, c("waic_C_minus_D", "hurdle_preferred"), mean), "chicken_waic.csv")
  put(agg(m, "model", "sec", median), "chicken_seconds.csv")
  full <- length(cfg$traits) * length(cfg$zeros_chicken) * 3 + length(intersect(cfg$beta_traits, cfg$traits)) *
    length(cfg$zeros_chicken) * length(cfg$beta_other)
  say("chicken: %d of %d setting replicates finished", nrow(unique(m[c(key, "rep")])), full * cfg$n_rep_chicken)
}
writeLines(capture.output(sessionInfo()), file.path(tab, "session_info.txt"))   # software versions
say("DONE collect")
