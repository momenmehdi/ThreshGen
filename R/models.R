## Fit every model to one training set and predict the validation birds.

## Four ordered classes: zero, and positive records cut at their 50th and 80th percentiles
make_y_ord <- function(y) {
  brks <- unique(c(-Inf, 0, quantile(y[y > 0], c(.5, .8)), Inf))
  cut(y, breaks = brks, labels = FALSE, right = TRUE) - 1L
}

## Eigenvectors of G among birds `tr`, and the map from them to birds `te`
rotate_G <- function(G, tr, te) {
  e <- eigen(G[tr, tr], symmetric = TRUE)
  P <- G[te, tr, drop = FALSE] %*% e$vectors
  M <- sweep(P, 2, e$values, "/")
  list(W = e$vectors, lam = e$values, M = M,
       cv = pmax(diag(G)[te] - rowSums(P * M), 0), dbar = mean(diag(G)[tr]))
}

## Gauss-Hermite rule for a standard normal variable (Golub and Welsch 1969)
gauss_hermite <- function(n) {
  J <- matrix(0, n, n)
  J[cbind(1:(n - 1), 2:n)] <- J[cbind(2:n, 1:(n - 1))] <- sqrt(1:(n - 1))
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values, w = e$vectors[1, ]^2)
}

## S that puts the prior mode at half the variance of v left by the fixed effects X
prior_scale <- function(v, X, nu = 4) 0.5 * var(lm.fit(X, v)$residuals) * (nu + 2) / nu

## y       : records with zeros            y_full : complete records, or NULL
## X       : fixed-effect design           xb     : row at which phenotypes are predicted
## grp     : class (sex) within which the smallest positive record is found
## r       : rotate_G(G, tr, te), if already computed
## constants : named constants c of log(y + c); NULL keeps only c = 0.5
## indicator : also fit the linear model to the zero / nonzero record
## thin    : keep every thin-th draw for WAIC and posterior predictive checks
## prior   : scale S of the scaled inverse chi-square prior (4 degrees of freedom) of the
##           variances of log records. "data": prior mode at half the variance of the
##           records, after fixed effects, for both the genetic and the residual variance (as in BGLR with
##           R2 = 0.5). "submitted": S = 1. Liabilities have S = 1 in both cases.
## Every element has a_int and a_occ (breeding values for intensity and occurrence,
## the same vector unless the model separates them), exp (expected phenotype),
## chains (variance components and heritabilities) and sec (seconds).
fit_all <- function(y, G, X, tr, te, y_full = NULL, link = c("logit", "probit"),
                    grp = rep(1, length(y)), xb = colMeans(X), r = rotate_G(G, tr, te),
                    nIter = 12000, burnin = 2000, thin = 0, constants = NULL,
                    indicator = FALSE, prior = c("data", "submitted")) {
  link <- match.arg(link); prior <- match.arg(prior)
  yt <- y[tr]; pos <- yt > 0; Xt <- X[tr, , drop = FALSE]; Xp <- Xt[pos, , drop = FALSE]
  if (sum(pos) < 20) stop("fewer than 20 positive training records")
  timed <- function(expr) { s <- proc.time()[[3]]; v <- expr; v$sec <- proc.time()[[3]] - s; v }
  eig_sec <- system.time(rp <- rotate_G(G, tr[pos], c(te, tr[!pos])))[[3]]
  is_te <- seq_along(te)
  floor_of <- tapply(yt[pos], factor(grp[tr][pos], levels = unique(grp)), min)
  floor_of[is.na(floor_of)] <- min(yt[pos])
  fl <- as.numeric(floor_of[as.character(grp)])            # one value per bird

  S_of <- function(v, X) if (prior == "data") prior_scale(v, X) else 1
  draws <- function(...) sapply(list(...), as.numeric)
  h2 <- function(va, ve, d) va * d / (va * d + ve)
  lin <- function(v, r, X, const = 0, th = thin) timed({
    f <- fast_linear(r$W, r$lam, X, v, r$M[is_te, , drop = FALSE], r$cv[is_te], xb, nIter, burnin, th, S = S_of(v, X))
    list(a_int = f$a_test[, 1], a_occ = f$a_test[, 1], exp = f$exp_test[, 1] - const, eta = f$eta,
         chains = draws(va = f$va, ve = f$ve, h2 = h2(f$va, f$ve, r$dbar)))
  })

  out <- list(
    A_const   = lin(log(yt + 0.5), r, Xt, 0.5),            # the usual choice of constant
    A_floor   = lin(log(pmax(yt, fl[tr])), r, Xt),         # zeros at the smallest positive record
    A_missing = lin(log(yt[pos]), rp, Xp, th = 0))         # zeros as missing
  for (k in names(constants)) out[[k]] <- lin(log(yt + constants[[k]]), r, Xt, constants[[k]], th = 0)
  if (indicator) {
    out$A_indicator <- lin(as.numeric(pos), r, Xt, th = 0)
    out$A_indicator$exp <- out$A_indicator$a_int           # not a log record
  }
  out$B <- timed({
    yo <- make_y_ord(yt)
    f <- fast_threshold(r$W, r$lam, Xt, yo, as.numeric(tapply(yt, yo, mean)), r$M, r$cv, xb,
                        nIter, burnin)
    list(a_int = f$a_test[, 1], a_occ = f$a_test[, 1], exp = f$exp_test[, 1],
         chains = cbind(draws(va = f$va, h2 = h2(f$va, 1, r$dbar)), f$tau[, -1, drop = FALSE]))
  })
  out$C <- timed({
    gh <- gauss_hermite(12)
    f <- fast_hurdle(r$W, r$lam, Xt, as.integer(pos), r$M, r$cv, rp$W, rp$lam, Xp, log(yt[pos]),
                     rp$M[is_te, , drop = FALSE], rp$cv[is_te], xb, link == "logit",
                     if (link == "logit") G[tr, tr] else matrix(0, 1, 1),
                     rp$M[-is_te, , drop = FALSE], rp$cv[-is_te], gh$x, gh$w, nIter, burnin, thin,
                     Sm = S_of(log(yt[pos]), Xp))
    list(a_int = f$amu_test[, 1], a_occ = f$ah_test[, 1], exp = f$exp_test[, 1], eta_h = f$eta_h, eta = f$eta_mu,
         chains = draws(va_occ = f$vah, va = f$vamu, ve = f$ve,
                        h2_occ = h2(f$vah, if (link == "logit") pi^2 / 3 else 1, r$dbar),
                        h2 = h2(f$vamu, f$ve, rp$dbar)))
  })
  out$D <- timed({
    lim <- log(fl)
    f <- fast_tobit(r$W, r$lam, Xt, log(pmax(yt, fl[tr])), as.integer(!pos), lim[tr], lim[te],
                    r$M, r$cv, xb, nIter, burnin, thin, S = S_of(log(pmax(yt, fl[tr])), Xt))
    list(a_int = f$a_test[, 1], a_occ = f$a_test[, 1], exp = f$exp_test[, 1], eta = f$eta,
         chains = draws(va = f$va, ve = f$ve, h2 = h2(f$va, f$ve, r$dbar)))
  })
  if (!is.null(y_full)) out$complete <- lin(log(y_full[tr]), r, Xt, th = 0)
  out$C$sec <- out$C$sec + eig_sec
  attr(out, "link") <- link
  attr(out, "limit") <- log(fl[tr])
  attr(out, "thin") <- thin
  out
}
