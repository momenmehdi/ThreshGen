// Fast Gibbs samplers for the linear, threshold, hurdle (probit) and Tobit
// genomic animal models.
//
// Every sampler works on the training birds only and in the eigenvectors of
// their relationship matrix, K = W diag(lam) W'. The breeding values then have
// independent full conditionals, so no Cholesky factorization is needed inside
// the chain. Breeding values of validation birds follow from
//   E(a_test | a_train) = K_test,train K^-1 a_train.
// Priors are those of the Run 2 code: scaled inverse chi-square, nu = 4, S = 1,
// for variances; flat for fixed effects and thresholds.
//
// Arguments shared by all samplers
//   W, lam : eigenvectors and eigenvalues of K among the training birds
//   X      : fixed-effect design of the training birds
//   M      : K_test,train * W * diag(1 / lam), maps rotated values to test birds

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace Rcpp;

static double rtnorm(double mu, double sd, double lo, double hi) {
  // truncated normal, drawn from the tail that is numerically safe
  double a = (lo - mu) / sd, b = (hi - mu) / sd, x;
  bool upper = a > 0;
  double pa = R::pnorm(a, 0, 1, !upper, 0), pb = R::pnorm(b, 0, 1, !upper, 0);
  x = R::qnorm(R::runif(std::min(pa, pb), std::max(pa, pb)), 0, 1, !upper, 0);
  if (!std::isfinite(x)) x = std::isfinite(a) ? a : b;
  return mu + sd * x;
}

// One draw of the fixed effects b and rotated breeding values u, given rotated
// records yt. `mean_u` returns E(u | b, yt), which gives lower-variance averages.
struct Rotated {
  arma::mat Xt, R;          // rotated design; upper Cholesky factor of X'X
  const arma::vec& lam;
  arma::vec b, u, mean_u;
  Rotated(const arma::mat& W, const arma::vec& lam_, const arma::mat& X)
    : Xt(W.t() * X), R(arma::chol(X.t() * X)), lam(lam_),
      b(X.n_cols, arma::fill::zeros), u(lam_.n_elem, arma::fill::zeros),
      mean_u(lam_.n_elem, arma::fill::zeros) {}
  void draw(const arma::vec& yt, double va, double ve) {
    arma::vec rhs = Xt.t() * (yt - u);
    arma::vec z = arma::solve(arma::trimatl(R.t()), rhs) +
                  std::sqrt(ve) * arma::randn<arma::vec>(b.n_elem);
    b = arma::solve(arma::trimatu(R), z);
    arma::vec C = 1.0 / (1.0 / ve + 1.0 / (lam * va));
    mean_u = C % (yt - Xt * b) / ve;
    u = mean_u + arma::sqrt(C) % arma::randn<arma::vec>(u.n_elem);
  }
  double draw_va(double nu, double S) const {
    return (arma::accu(arma::square(u) / lam) + nu * S) / R::rchisq(u.n_elem + nu);
  }
  double draw_ve(const arma::vec& yt, double nu, double S) const {
    return (arma::accu(arma::square(yt - Xt * b - u)) + nu * S) / R::rchisq(u.n_elem + nu);
  }
};

// Joint rescaling of liabilities l, thresholds, b, u and va by a random factor
// (parameter expansion). It leaves the posterior unchanged and speeds up mixing.
// df counts the free thresholds plus the fixed effects.
static double rescale(arma::vec& l, Rotated& g, double& va, const arma::vec& fitted,
                      int df, double nu, double S) {
  double n = l.n_elem, rss = arma::accu(arma::square(l - fitted));
  double lg = R::rnorm(0, 2.4 / std::sqrt(2 * n)), k = std::exp(lg);
  double logr = (n + df - nu) * lg - 0.5 * rss * (k * k - 1) -
                0.5 * nu * S / va * (1 / (k * k) - 1);
  if (std::log(R::runif(0, 1)) >= logr) return 1;
  l *= k; g.b *= k; g.u *= k; g.mean_u *= k; va *= k * k;
  return k;
}

// ---- Linear model for a continuous record y (any transformation) ----
// [[Rcpp::export]]
List fast_linear(const arma::mat& W, const arma::vec& lam, const arma::mat& X,
                 const arma::vec& y, const arma::mat& M, int nIter, int burnin,
                 double nu = 4, double S = 1) {
  arma::vec yt = W.t() * y, acc(lam.n_elem, arma::fill::zeros);
  Rotated g(W, lam, X);
  double va = 1, ve = 1;
  int nk = nIter - burnin;
  arma::vec kva(nk), kve(nk);
  for (int it = 0; it < nIter; it++) {
    g.draw(yt, va, ve);
    ve = g.draw_ve(yt, nu, S);
    va = g.draw_va(nu, S);
    if (it >= burnin) { acc += g.mean_u; kva[it - burnin] = va; kve[it - burnin] = ve; }
  }
  return List::create(_["a_test"] = arma::vec(M * (acc / nk)), _["va"] = kva, _["ve"] = kve);
}

// ---- Threshold model; y_ord is 0, ..., K - 1 ----
// [[Rcpp::export]]
List fast_threshold(const arma::mat& W, const arma::vec& lam, const arma::mat& X,
                    const arma::ivec& y_ord, const arma::mat& M, int nIter, int burnin,
                    double nu = 4, double S = 1) {
  int n = y_ord.n_elem, K = y_ord.max() + 1, nk = nIter - burnin;
  arma::vec tau(K + 1);
  tau[0] = R_NegInf; tau[K] = R_PosInf;
  for (int k = 1; k < K; k++) tau[k] = k - 1;       // first threshold fixed at 0
  Rotated g(W, lam, X);
  arma::vec acc(n, arma::fill::zeros), l(n), kva(nk);
  arma::mat ktau(nk, K - 1);
  double va = 1;
  double step = 0.1;                                // proposal SD, tuned in burn-in
  int accepted = 0;
  for (int it = 0; it < nIter; it++) {
    arma::vec eta = X * g.b + W * g.u;
    if (K > 2) {
      // thresholds updated with the liabilities integrated out (Cowles 1996)
      arma::vec prop = tau;
      double logr = 0;
      for (int k = 2; k < K; k++) {
        prop[k] = rtnorm(tau[k], step, prop[k - 1], tau[k + 1]);
        logr += std::log(R::pnorm(tau[k + 1], tau[k], step, 1, 0) - R::pnorm(prop[k - 1], tau[k], step, 1, 0)) -
                std::log(R::pnorm(prop[k + 1], prop[k], step, 1, 0) - R::pnorm(tau[k - 1], prop[k], step, 1, 0));
      }
      for (int i = 0; i < n; i++) if (y_ord[i] > 0) {
        int c = y_ord[i];
        logr += std::log(R::pnorm(prop[c + 1] - eta[i], 0, 1, 1, 0) - R::pnorm(prop[c] - eta[i], 0, 1, 1, 0)) -
                std::log(R::pnorm(tau[c + 1] - eta[i], 0, 1, 1, 0) - R::pnorm(tau[c] - eta[i], 0, 1, 1, 0));
      }
      if (std::log(R::runif(0, 1)) < logr) { tau = prop; accepted++; }
      if (it < burnin && (it + 1) % 100 == 0) {
        step *= accepted > 35 ? 1.2 : (accepted < 25 ? 0.8 : 1.0);
        accepted = 0;
      }
    }
    for (int i = 0; i < n; i++) l[i] = rtnorm(eta[i], 1, tau[y_ord[i]], tau[y_ord[i] + 1]);
    g.draw(W.t() * l, va, 1);
    va = g.draw_va(nu, S);
    double f = rescale(l, g, va, X * g.b + W * g.u, K - 2 + X.n_cols, nu, S);
    for (int k = 2; k < K; k++) tau[k] *= f;
    if (it >= burnin) {
      acc += g.mean_u; kva[it - burnin] = va;
      ktau.row(it - burnin) = tau.subvec(1, K - 1).t();
    }
  }
  return List::create(_["a_test"] = arma::vec(M * (acc / nk)), _["va"] = kva, _["tau"] = ktau);
}

// ---- Tobit model: y holds log records, censored records lie below `limit` ----
// [[Rcpp::export]]
List fast_tobit(const arma::mat& W, const arma::vec& lam, const arma::mat& X,
                const arma::vec& y, const arma::uvec& censored, double limit,
                const arma::mat& M, int nIter, int burnin, double nu = 4, double S = 1) {
  int n = y.n_elem, nk = nIter - burnin;
  arma::vec l = y;
  for (int i = 0; i < n; i++) if (censored[i]) l[i] = limit;
  Rotated g(W, lam, X);
  arma::vec acc(n, arma::fill::zeros), kva(nk), kve(nk);
  double va = 1, ve = 1;
  for (int it = 0; it < nIter; it++) {
    arma::vec yt = W.t() * l;
    g.draw(yt, va, ve);
    ve = g.draw_ve(yt, nu, S);
    va = g.draw_va(nu, S);
    arma::vec eta = X * g.b + W * g.u;
    double sd = std::sqrt(ve);
    for (int i = 0; i < n; i++) if (censored[i]) l[i] = rtnorm(eta[i], sd, R_NegInf, limit);
    if (it >= burnin) { acc += g.mean_u; kva[it - burnin] = va; kve[it - burnin] = ve; }
  }
  return List::create(_["a_test"] = arma::vec(M * (acc / nk)), _["va"] = kva, _["ve"] = kve);
}

// ---- Hurdle model: probit occurrence and log-normal intensity ----
// Suffix h: all training birds. Suffix p: birds with a positive record.
// cvh, cvp : Var(a_test | a_train) / va, one value per test bird.
// xb       : fixed-effect row at which predictions are made (the mean row).
// comb is the posterior mean of P(y > 0) E(y | y > 0) for each test bird. Given
// each draw, the expectation over the test bird's own deviation is exact.
// [[Rcpp::export]]
List fast_hurdle(const arma::mat& Wh, const arma::vec& lamh, const arma::mat& Xh,
                 const arma::uvec& positive, const arma::mat& Mh, const arma::vec& cvh,
                 const arma::mat& Wp, const arma::vec& lamp, const arma::mat& Xp,
                 const arma::vec& logy, const arma::mat& Mp, const arma::vec& cvp,
                 const arma::rowvec& xb, int nIter, int burnin,
                 double nu = 4, double S = 1) {
  int n = Xh.n_rows, nt = Mh.n_rows, nk = nIter - burnin;
  Rotated h(Wh, lamh, Xh), m(Wp, lamp, Xp);
  arma::vec l(n), yt = Wp.t() * logy;
  arma::vec acch(n, arma::fill::zeros), accm(lamp.n_elem, arma::fill::zeros);
  arma::vec comb(nt, arma::fill::zeros), kvah(nk), kvam(nk), kve(nk);
  double vah = 1, vam = 1, ve = 1;
  for (int it = 0; it < nIter; it++) {
    arma::vec eta = Xh * h.b + Wh * h.u;
    for (int i = 0; i < n; i++)
      l[i] = positive[i] ? rtnorm(eta[i], 1, 0, R_PosInf) : rtnorm(eta[i], 1, R_NegInf, 0);
    h.draw(Wh.t() * l, vah, 1);
    vah = h.draw_va(nu, S);
    rescale(l, h, vah, Xh * h.b + Wh * h.u, Xh.n_cols, nu, S);
    m.draw(yt, vam, ve);
    ve = m.draw_ve(yt, nu, S);
    vam = m.draw_va(nu, S);
    if (it >= burnin) {
      acch += h.mean_u; accm += m.mean_u;
      double fh = arma::as_scalar(xb * h.b), fm = arma::as_scalar(xb * m.b) + ve / 2;
      arma::vec ah = Mh * h.u, am = Mp * m.u;
      for (int j = 0; j < nt; j++)
        comb[j] += R::pnorm((fh + ah[j]) / std::sqrt(1 + vah * cvh[j]), 0, 1, 1, 0) *
                   std::exp(fm + am[j] + vam * cvp[j] / 2);
      kvah[it - burnin] = vah; kvam[it - burnin] = vam; kve[it - burnin] = ve;
    }
  }
  return List::create(_["comb"] = arma::vec(comb / nk),
                      _["ah_test"] = arma::vec(Mh * (acch / nk)),
                      _["amu_test"] = arma::vec(Mp * (accm / nk)),
                      _["vah"] = kvah, _["vamu"] = kvam, _["ve"] = kve);
}
