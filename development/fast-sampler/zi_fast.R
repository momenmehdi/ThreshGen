## Fit all models to one training set and predict the validation birds.
## Needs zi_fast.cpp, compiled with Rcpp::sourceCpp("zi_fast.cpp").

make_y_ord <- function(y) {
  brks <- unique(c(-Inf, 0, quantile(y[y > 0], c(.5, .8)), Inf))
  cut(y, breaks = brks, labels = FALSE, right = TRUE) - 1L
}

## Eigenvectors of G among birds `tr`, and the map from them to birds `te`
rotate_G <- function(G, tr, te) {
  e <- eigen(G[tr, tr], symmetric = TRUE)
  P <- G[te, tr] %*% e$vectors
  M <- sweep(P, 2, e$values, "/")
  list(W = e$vectors, lam = e$values, M = M, cv = pmax(diag(G)[te] - rowSums(P * M), 0))
}

## y: records with zeros; y_full: complete records, or NULL when unknown
## X: fixed-effect design for all birds; xb: row of X at which Model C predicts
fit_all <- function(y, G, X, tr, te, y_full = NULL, xb = colMeans(X),
                    nIter = 12000, burnin = 2000) {
  yt <- y[tr]; pos <- yt > 0; Xt <- X[tr, , drop = FALSE]; Xp <- Xt[pos, , drop = FALSE]
  r  <- rotate_G(G, tr, te)
  rp <- rotate_G(G, tr[pos], te)
  ymin <- min(yt[pos])
  lin <- function(v, r, X) fast_linear(r$W, r$lam, X, v, r$M, nIter, burnin)
  out <- list(
    A_const   = lin(log(yt + 0.5), r, Xt),                    # constant 0.5
    A_floor   = lin(log(pmax(yt, ymin)), r, Xt),              # zeros at smallest positive record
    A_missing = lin(log(yt[pos]), rp, Xp),                    # zeros as missing
    B = fast_threshold(r$W, r$lam, Xt, make_y_ord(yt), r$M, nIter, burnin),
    C = fast_hurdle(r$W, r$lam, Xt, as.integer(pos), r$M, r$cv, rp$W, rp$lam, Xp,
                    log(yt[pos]), rp$M, rp$cv, xb, nIter, burnin),
    D = fast_tobit(r$W, r$lam, Xt, log(pmax(yt, ymin)), as.integer(!pos), log(ymin),
                   r$M, nIter, burnin))
  if (!is.null(y_full)) out$complete <- lin(log(y_full[tr]), r, Xt)
  out
}
