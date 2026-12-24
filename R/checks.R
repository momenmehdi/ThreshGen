## Convergence, model fit and evaluation.

## Posterior mean, SD and effective sample size; R-hat when a second chain is given
chain_summary <- function(c1, c2 = NULL) {
  ess <- function(x) as.numeric(coda::effectiveSize(x))
  rhat <- function(x, y) {                                 # split R-hat, two chains
    h <- floor(length(x) / 2)
    m <- cbind(x[1:h], x[h + 1:h], y[1:h], y[h + 1:h])
    W <- mean(apply(m, 2, var))
    sqrt(((h - 1) / h * W + var(colMeans(m))) / W)
  }
  p <- colnames(c1); p[p == ""] <- paste0("threshold", seq_len(sum(p == "")) + 1)
  data.frame(parameter = p, mean = colMeans(c1), sd = apply(c1, 2, sd), ess = apply(c1, 2, ess),
             rhat = if (is.null(c2)) NA else sapply(seq_len(ncol(c1)), function(j) rhat(c1[, j], c2[, j])),
             row.names = NULL)
}

waic_of <- function(ll) {                                  # ll: birds x draws
  top <- apply(ll, 1, max)
  lppd <- sum(top + log(rowMeans(exp(ll - top))))
  p <- sum(apply(ll, 1, var))
  c(waic = -2 * (lppd - p), p_waic = p)
}

skew <- function(x) mean((x - mean(x))^3) / mean((x - mean(x))^2)^1.5
ppc_stats <- function(y) {
  lp <- log(y[y > 0])
  c(share_zero = mean(y <= 0), mean_log = mean(lp), sd_log = sd(lp), skew_log = skew(lp))
}

## WAIC of the hurdle and Tobit models, which both give a likelihood for the same
## records (a point mass at zero and a density above it), and posterior predictive
## checks for these two and for the linear models. The linear and threshold models
## have no WAIC here: a density at zero or a class probability is not comparable.
fit_checks <- function(fits, y) {
  pos <- y > 0; ly <- log(y[pos]); lim <- attr(fits, "limit")
  keep <- (seq_len(ncol(fits$D$eta))) * attr(fits, "thin")
  sdev <- function(f) sqrt(f$chains[keep, "ve"])
  n <- length(y); S <- length(keep)
  noise <- function(s) matrix(rnorm(n * S), n) * rep(s, each = n)
  inv <- if (attr(fits, "link") == "logit") plogis else pnorm

  sD <- sdev(fits$D); sC <- sdev(fits$C)
  llD <- matrix(0, n, S); llC <- matrix(0, n, S)
  sm <- function(s, k) rep(s, each = k)
  llD[!pos, ] <- pnorm(lim[!pos], fits$D$eta[!pos, ], sm(sD, sum(!pos)), log.p = TRUE)
  llD[pos, ]  <- dnorm(ly, fits$D$eta[pos, ], sm(sD, sum(pos)), log = TRUE) - ly
  p <- inv(fits$C$eta_h)
  llC[!pos, ] <- log1p(-p[!pos, ])
  llC[pos, ]  <- log(p[pos, ]) + dnorm(ly, fits$C$eta[pos, ], sm(sC, sum(pos)), log = TRUE) - ly
  waic <- rbind(C = waic_of(llC), D = waic_of(llD))

  lD <- fits$D$eta + noise(sD)
  sims <- list(
    A_const = pmax(exp(fits$A_const$eta + noise(sdev(fits$A_const))) - 0.5, 0),
    A_floor = exp(fits$A_floor$eta + noise(sdev(fits$A_floor))),
    C = exp(fits$C$eta + noise(sC)) * (matrix(runif(n * S), n) < p),
    D = exp(lD) * (lD > lim))
  seen <- list(A_const = y, A_floor = ifelse(pos, y, exp(lim)), C = y, D = y)
  ppc <- do.call(rbind, lapply(names(sims), function(m) {
    obs <- ppc_stats(seen[[m]])
    rep <- apply(sims[[m]], 2, ppc_stats)
    data.frame(model = m, statistic = names(obs), observed = obs,
               predicted = rowMeans(rep, na.rm = TRUE),
               p_value = rowMeans(rep >= obs, na.rm = TRUE), row.names = NULL)
  }))
  list(waic = data.frame(model = rownames(waic), waic, row.names = NULL), ppc = ppc)
}

safe_cor <- function(x, y, ...) if (sd(x) > 0 && sd(y) > 0) cor(x, y, ...) else NA_real_
top_overlap <- function(pred, truth, q = 0.2) {
  k <- ceiling(length(truth) * q)
  length(intersect(order(-pred)[1:k], order(-truth)[1:k])) / k
}

## Average of a statistic over the classes of g, weighted by class size
within_class <- function(f, pred, truth, g) {
  v <- sapply(split(seq_along(g), g), function(i) if (length(i) > 4) f(pred[i], truth[i]) else NA)
  w <- as.numeric(table(factor(g, levels = names(v))))
  sum(v * w, na.rm = TRUE) / sum(w[!is.na(v)])
}
