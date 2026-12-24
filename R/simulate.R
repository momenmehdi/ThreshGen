## Zero-generating mechanisms.

scale_to_h2 <- function(a, h2, ve) a * sqrt(h2 * ve / (1 - h2) / var(a))

## A second genetic value with an exact realized correlation rg to a1
correlate <- function(a1, a2, rg) {
  s1 <- as.numeric(scale(a1))
  s2 <- as.numeric(scale(lm(a2 ~ s1)$residuals))
  rg * s1 + sqrt(1 - rg^2) * s2
}

find_intercept <- function(zero, h) uniroot(function(i) mean(plogis(i + h)) - (1 - zero), c(-40, 40))$root

## Records with zeros and the true values of every bird.
## mechanism: "separate"  occurrence has its own liability (genetic correlation rg)
##            "tail"      P(zero) falls with the record itself, with slope beta
##            "threshold" the lowest records are zero
## a1, a2 : unscaled genetic values. X, b : fixed effects of log intensity.
## e, u   : residual (SD 1) and uniform deviates, shared by all zero levels.
simulate_records <- function(mechanism, rg, h2, zero, a1, a2, X, b, h_fixed, e, u,
                             sdlog = 0.5, beta = 1.5) {
  n <- length(a1); mbar <- sum(colMeans(X) * b)
  if (mechanism == "separate") {
    a_occ <- scale_to_h2(a1, h2, pi^2 / 3)
    a_int <- scale_to_h2(correlate(a1, a2, rg), h2, sdlog^2)
  } else a_occ <- a_int <- scale_to_h2(a1, h2, sdlog^2)
  logy <- as.numeric(X %*% b) + a_int + sdlog * e
  m <- mbar + a_int                                        # average fixed effects
  if (mechanism == "separate") {
    i0 <- find_intercept(zero, h_fixed + a_occ)
    is_zero <- u > plogis(i0 + h_fixed + a_occ)
    expected <- plogis(i0 + mean(h_fixed) + a_occ) * exp(m + sdlog^2 / 2)
  } else if (mechanism == "tail") {
    z <- function(v) (v - mean(logy)) / sd(logy)
    i0 <- find_intercept(zero, beta * z(logy))
    is_zero <- u > plogis(i0 + beta * z(logy))
    gh <- gauss_hermite(40)
    expected <- as.numeric(sapply(gh$x, function(q) {
      v <- m + sdlog * q
      exp(v) * plogis(i0 + beta * z(v))
    }) %*% gh$w)
  } else {
    t0 <- sort(logy)[round(n * zero)]
    is_zero <- logy <= t0
    expected <- exp(m + sdlog^2 / 2) * pnorm((m + sdlog^2 - t0) / sdlog)
  }
  y_full <- exp(logy)
  list(y = ifelse(is_zero, 0, y_full), y_full = y_full,
       a_occ = a_occ, a_int = a_int, expected = expected)
}

## Zeros in real complete records, assigned within the classes of g (sex).
## a_occ: simulated genetic value for occurrence, used by "separate" only
add_zeros <- function(y, zero, mechanism, g, beta = 1.5, a_occ = NULL) {
  for (i in split(seq_along(y), g)) {
    n0 <- round(length(i) * zero)
    if (mechanism == "threshold") {
      y[i[order(y[i])][seq_len(n0)]] <- 0
    } else {
      h <- if (mechanism == "tail") beta * as.numeric(scale(y[i])) else a_occ[i]
      y[i[runif(length(i)) > plogis(find_intercept(zero, h) + h)]] <- 0
    }
  }
  y
}
