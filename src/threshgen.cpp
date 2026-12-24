// Fast Gibbs samplers for the linear, threshold, hurdle (probit or logit) and Tobit
// genomic animal models.
//
// Every sampler works on the training birds only and in the eigenvectors of
// their relationship matrix, K = W diag(lam) W'. The breeding values then have
// independent full conditionals, so no Cholesky factorization is needed inside
// the chain. Breeding values of validation birds follow from
//   E(a_test | a_train) = K_test,train K^-1 a_train.
// Priors: scaled inverse chi-square (nu, S) for variances, flat for fixed effects
// and thresholds (for liabilities, on the scale of the phenotypic SD). S is used for every variance of a model, except in the hurdle
// model, where Sm is used for the variances of the intensity part.
//
// Arguments shared by all samplers
//   W, lam : eigenvectors and eigenvalues of K among the training birds
//   X      : fixed-effect design of the training birds
//   M      : K_test,train * W * diag(1 / lam), maps rotated values to test birds
//   cv     : Var(a_test | a_train) / va, one value per test bird
//   xb     : fixed-effect row at which phenotypes are predicted (the mean row)
//   thin   : if above 0, every thin-th draw of the linear predictor of the
//            training birds is returned, for WAIC and posterior predictive checks
// `exp_test` is the posterior mean of the expected phenotype of each test bird
// at the fixed effects xb. It is averaged over iterations, and within each draw
// the expectation over the bird's own deviation from a_train is exact.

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
  // Liability models: thresholds and fixed effects have flat priors on the scale
  // of the phenotypic SD, sqrt(residual + va). Flat priors on the scale of the
  // residual SD leave the posterior of a threshold model with free thresholds
  // improper: it does not vanish as va grows. free_loc counts these parameters.
  double free_loc = 0, residual = 1;
  double log_prior_scale(double va) const { return -free_loc / 2 * std::log(residual + va); }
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
  // liability models: conjugate proposal, corrected for log_prior_scale
  double draw_va(double now, double nu, double S) const {
    double va = (arma::accu(arma::square(u) / lam) + nu * S) / R::rchisq(u.n_elem + nu);
    return std::log(R::runif(0, 1)) < log_prior_scale(va) - log_prior_scale(now) ? va : now;
  }
};

// Gaussian records: variances, fixed effects and breeding values drawn in turn from
//   p(va, ve | b, yt), p(b | va, ve, yt), p(u | b, va, ve, yt).
// The breeding values are integrated out of the first two, where the rotated
// records are independent with variances lam va + ve. The variances are updated
// by random walks on log(va + ve) and logit(va / (va + ve)), tuned in burn-in.
struct Collapsed {
  double step[2] = {0.1, 0.5};
  int accepted[2] = {0, 0}, tried = 0;
  static double target(const arma::vec& e2, const arma::vec& lam, double va, double ve,
                       double nu, double S) {
    arma::vec d = lam * va + ve;
    return -0.5 * arma::accu(arma::log(d) + e2 / d) - nu / 2 * std::log(va * ve) -
           nu * S / 2 * (1 / va + 1 / ve);
  }
  void operator()(Rotated& g, const arma::vec& yt, double& va, double& ve, bool tune,
                  double nu, double S) {
    arma::vec e2 = arma::square(yt - g.Xt * g.b);
    double now = target(e2, g.lam, va, ve, nu, S);
    tried++;
    for (int j = 0; j < 2; j++) {
      double total = va + ve, odds = va / ve, move = std::exp(R::rnorm(0, step[j]));
      if (j == 0) total *= move; else odds *= move;
      double va2 = total * odds / (1 + odds), ve2 = total / (1 + odds);
      double then = target(e2, g.lam, va2, ve2, nu, S);
      if (std::log(R::runif(0, 1)) < then - now) { va = va2; ve = ve2; now = then; accepted[j]++; }
    }
    if (tune && tried == 100) {
      for (int j = 0; j < 2; j++) {
        step[j] *= accepted[j] > 50 ? 1.3 : (accepted[j] < 30 ? 0.75 : 1.0);
        accepted[j] = 0;
      }
      tried = 0;
    }
    arma::vec d = g.lam * va + ve;
    arma::mat Xw = g.Xt.each_col() / arma::sqrt(d);
    arma::mat Rb = arma::chol(Xw.t() * Xw);
    arma::vec rhs = Xw.t() * (yt / arma::sqrt(d));
    g.b = arma::solve(arma::trimatu(Rb), arma::solve(arma::trimatl(Rb.t()), rhs) +
                                           arma::randn<arma::vec>(g.b.n_elem));
    arma::vec C = 1.0 / (1.0 / ve + 1.0 / (g.lam * va));
    g.mean_u = C % (yt - g.Xt * g.b) / ve;
    g.u = g.mean_u + arma::sqrt(C) % arma::randn<arma::vec>(g.u.n_elem);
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
                0.5 * nu * S / va * (1 / (k * k) - 1) +
                g.log_prior_scale(k * k * va) - g.log_prior_scale(va);
  if (std::log(R::runif(0, 1)) >= logr) return 1;
  l *= k; g.b *= k; g.u *= k; g.mean_u *= k; va *= k * k;
  return k;
}

// Second update of va: u is rescaled with va while u / sqrt(va) stays fixed, and the
// liabilities are integrated out (an interweaving step, Yu and Meng 2011). It
// mixes well where the direct update of va given u does not. `loglik` is the
// log-likelihood of the records given the linear predictor.
struct ScaleMove {
  double step = 0.5;
  int accepted = 0, tried = 0;
  template <class F>
  void operator()(Rotated& g, double& va, const arma::vec& fixed, arma::vec& eta,
                  F loglik, bool tune, double nu, double S) {
    double now = loglik(eta);
    for (int rep = 0; rep < 2; rep++) {
      double lg = R::rnorm(0, step), va2 = va * std::exp(lg), k = std::exp(lg / 2);
      arma::vec eta2 = fixed + k * (eta - fixed);
      double then = loglik(eta2);
      double logr = then - now - nu / 2 * lg - nu * S / 2 * (1 / va2 - 1 / va) +
                    g.log_prior_scale(va2) - g.log_prior_scale(va);
      tried++;
      if (std::log(R::runif(0, 1)) < logr) {
        va = va2; g.u *= k; g.mean_u *= k; eta = eta2; now = then; accepted++;
      }
    }
    if (tune && tried >= 100) {
      double rate = double(accepted) / tried;
      step *= rate > 0.5 ? 1.3 : (rate < 0.3 ? 0.75 : 1.0);
      accepted = tried = 0;
    }
  }
};

// ---- Linear model for a log record y; exp_test is on the exp(y) scale ----
// [[Rcpp::export]]
List fast_linear(const arma::mat& W, const arma::vec& lam, const arma::mat& X,
                 const arma::vec& y, const arma::mat& M, const arma::vec& cv,
                 const arma::rowvec& xb, int nIter, int burnin, int thin = 0,
                 double nu = 4, double S = 1) {
  arma::vec yt = W.t() * y, acc(lam.n_elem, arma::fill::zeros), ex(M.n_rows, arma::fill::zeros);
  arma::mat keep(y.n_elem, thin > 0 ? (nIter - burnin) / thin : 0);
  Rotated g(W, lam, X);
  double va = S, ve = S;
  Collapsed gibbs;
  int nk = nIter - burnin;
  arma::vec kva(nk), kve(nk);
  for (int it = 0; it < nIter; it++) {
    gibbs(g, yt, va, ve, it < burnin, nu, S);
    if (it >= burnin) {
      int j = it - burnin;
      acc += g.mean_u; kva[j] = va; kve[j] = ve;
      ex += arma::exp(arma::as_scalar(xb * g.b) + ve / 2 + M * g.u + cv * (va / 2));
      if (thin > 0 && (j + 1) % thin == 0) keep.col(j / thin) = X * g.b + W * g.u;
    }
  }
  return List::create(_["a_test"] = arma::vec(M * (acc / nk)), _["exp_test"] = arma::vec(ex / nk),
                      _["va"] = kva, _["ve"] = kve, _["eta"] = keep);
}

// ---- Threshold model; y_ord is 0, ..., K - 1, catmean the mean record of each class ----
// [[Rcpp::export]]
List fast_threshold(const arma::mat& W, const arma::vec& lam, const arma::mat& X,
                    const arma::ivec& y_ord, const arma::vec& catmean, const arma::mat& M,
                    const arma::vec& cv, const arma::rowvec& xb, int nIter, int burnin,
                    double nu = 4, double S = 1) {
  int n = y_ord.n_elem, K = y_ord.max() + 1, nk = nIter - burnin;
  arma::vec tau(K + 1);
  tau[0] = R_NegInf; tau[K] = R_PosInf;
  for (int k = 1; k < K; k++) tau[k] = k - 1;       // first threshold fixed at 0
  Rotated g(W, lam, X);
  arma::vec acc(n, arma::fill::zeros), l(n), kva(nk), ex(M.n_rows, arma::fill::zeros);
  arma::mat ktau(nk, K - 1);
  double va = 1;
  double step = 0.1;                                // proposal SD, tuned in burn-in
  int accepted = 0;
  ScaleMove move;
  g.free_loc = X.n_cols + K - 2;
  for (int it = 0; it < nIter; it++) {
    arma::vec fixed = X * g.b, eta = fixed + W * g.u;
    move(g, va, fixed, eta, [&](const arma::vec& e) {
      double ll = 0;
      for (int i = 0; i < n; i++)
        ll += std::log(R::pnorm(tau[y_ord[i] + 1] - e[i], 0, 1, 1, 0) - R::pnorm(tau[y_ord[i]] - e[i], 0, 1, 1, 0));
      return ll;
    }, it < burnin, nu, S);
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
    va = g.draw_va(va, nu, S);
    double f = rescale(l, g, va, X * g.b + W * g.u, K - 2 + X.n_cols, nu, S);
    for (int k = 2; k < K; k++) tau[k] *= f;
    if (it >= burnin) {
      acc += g.mean_u; kva[it - burnin] = va;
      ktau.row(it - burnin) = tau.subvec(1, K - 1).t();
      arma::vec m = arma::as_scalar(xb * g.b) + M * g.u;
      for (arma::uword j = 0; j < m.n_elem; j++) {
        double s = std::sqrt(1 + va * cv[j]), below = 0;
        for (int k = 0; k < K; k++) {
          double upto = R::pnorm(tau[k + 1], m[j], s, 1, 0);
          ex[j] += catmean[k] * (upto - below);
          below = upto;
        }
      }
    }
  }
  return List::create(_["a_test"] = arma::vec(M * (acc / nk)), _["exp_test"] = arma::vec(ex / nk),
                      _["va"] = kva, _["tau"] = ktau);
}

// ---- Tobit model: y holds log records; censored records lie below their limit ----
// limit: one value per training bird; limit_test: one per test bird
// [[Rcpp::export]]
List fast_tobit(const arma::mat& W, const arma::vec& lam, const arma::mat& X,
                const arma::vec& y, const arma::uvec& censored, const arma::vec& limit,
                const arma::vec& limit_test, const arma::mat& M, const arma::vec& cv,
                const arma::rowvec& xb, int nIter, int burnin, int thin = 0,
                double nu = 4, double S = 1) {
  int n = y.n_elem, nk = nIter - burnin;
  arma::vec l = y;
  for (int i = 0; i < n; i++) if (censored[i]) l[i] = limit[i];
  Rotated g(W, lam, X);
  arma::vec acc(n, arma::fill::zeros), kva(nk), kve(nk), ex(M.n_rows, arma::fill::zeros);
  arma::mat keep(n, thin > 0 ? nk / thin : 0);
  double va = S, ve = S;
  Collapsed gibbs;
  for (int it = 0; it < nIter; it++) {
    arma::vec yt = W.t() * l;
    gibbs(g, yt, va, ve, it < burnin, nu, S);
    arma::vec eta = X * g.b + W * g.u;
    double sd = std::sqrt(ve);
    for (int i = 0; i < n; i++) if (censored[i]) l[i] = rtnorm(eta[i], sd, R_NegInf, limit[i]);
    if (it >= burnin) {
      int j = it - burnin;
      acc += g.mean_u; kva[j] = va; kve[j] = ve;
      arma::vec m = arma::as_scalar(xb * g.b) + M * g.u;
      for (arma::uword i = 0; i < m.n_elem; i++) {
        double v = ve + va * cv[i], s = std::sqrt(v);
        ex[i] += std::exp(m[i] + v / 2) * R::pnorm((m[i] + v - limit_test[i]) / s, 0, 1, 1, 0);
      }
      if (thin > 0 && (j + 1) % thin == 0) keep.col(j / thin) = eta;
    }
  }
  return List::create(_["a_test"] = arma::vec(M * (acc / nk)), _["exp_test"] = arma::vec(ex / nk),
                      _["va"] = kva, _["ve"] = kve, _["eta"] = keep);
}

// ---- Hurdle model: probit or logit occurrence and log-normal intensity ----
// Suffix h: all training birds. Suffix p: birds with a positive record.
// Kh           : relationship matrix of the training birds (used by the logit link)
// Mz, cvz      : as Mp and cvp, for the training birds with a zero record
// nodes, weights : Gauss-Hermite rule for the standard normal, for the logit link
static double occurrence(double m, double v, bool logit,
                         const arma::vec& nodes, const arma::vec& weights) {
  if (!logit) return R::pnorm(m / std::sqrt(1 + v), 0, 1, 1, 0);
  double s = std::sqrt(v), p = 0;
  for (arma::uword q = 0; q < nodes.n_elem; q++)
    p += weights[q] / (1 + std::exp(-(m + s * nodes[q])));
  return p;
}

// [[Rcpp::export]]
List fast_hurdle(const arma::mat& Wh, const arma::vec& lamh, const arma::mat& Xh,
                 const arma::uvec& positive, const arma::mat& Mh, const arma::vec& cvh,
                 const arma::mat& Wp, const arma::vec& lamp, const arma::mat& Xp,
                 const arma::vec& logy, const arma::mat& Mp, const arma::vec& cvp,
                 const arma::rowvec& xb, bool logit, const arma::mat& Kh,
                 const arma::mat& Mz, const arma::vec& cvz,
                 const arma::vec& nodes, const arma::vec& weights,
                 int nIter, int burnin, int thin = 0, double nu = 4, double S = 1,
                 double Sm = 1) {
  int n = Xh.n_rows, nt = Mh.n_rows, nk = nIter - burnin, ns = thin > 0 ? nk / thin : 0;
  Rotated h(Wh, lamh, Xh), m(Wp, lamp, Xp);
  arma::vec l(n), yt = Wp.t() * logy;
  arma::vec acch(n, arma::fill::zeros), accm(lamp.n_elem, arma::fill::zeros);
  arma::vec comb(nt, arma::fill::zeros), kvah(nk), kvam(nk), kve(nk);
  arma::mat keeph(n, ns), keepm(n, ns);     // keepm: intensity predictor of every training bird
  arma::uvec ip = arma::find(positive == 1), iz = arma::find(positive == 0);
  arma::mat Xz = Xh.rows(iz);
  arma::vec kappa = arma::conv_to<arma::vec>::from(positive) - 0.5;
  Function rpg = Environment::namespace_env("BayesLogit")["rpg"];
  double vah = 1, vam = Sm, ve = Sm;
  Collapsed gibbs;
  ScaleMove move;
  h.free_loc = Xh.n_cols;
  if (logit) h.residual = M_PI * M_PI / 3;
  for (int it = 0; it < nIter; it++) {
    arma::vec fixed = Xh * h.b, eta = fixed + Wh * h.u;
    move(h, vah, fixed, eta, [&](const arma::vec& e) {
      double ll = 0;
      for (int i = 0; i < n; i++) {
        double v = positive[i] ? e[i] : -e[i];
        ll += logit ? -std::log1p(std::exp(-v)) : R::pnorm(v, 0, 1, 1, 1);
      }
      return ll;
    }, it < burnin, nu, S);
    if (logit) {
      // Polya-Gamma augmentation (Polson et al. 2013); b, then a given b, drawn
      // jointly from the working records z = kappa / omega with variances 1 / omega
      arma::vec omega = as<arma::vec>(rpg(n, 1.0, NumericVector(eta.begin(), eta.end())));
      arma::vec z = kappa / omega;
      arma::mat V = vah * Kh;
      V.diag() += 1 / omega;
      arma::mat R = arma::chol(V);
      arma::mat Xs = arma::solve(arma::trimatl(R.t()), Xh);
      arma::mat Rb = arma::chol(Xs.t() * Xs);
      arma::vec zs = arma::solve(arma::trimatl(R.t()), z);
      h.b = arma::solve(arma::trimatu(Rb), arma::solve(arma::trimatl(Rb.t()), Xs.t() * zs) +
                                             arma::randn<arma::vec>(h.b.n_elem));
      arma::vec us = arma::sqrt(lamh * vah) % arma::randn<arma::vec>(n);
      arma::vec rs = z - Xh * h.b;
      arma::mat rhs(n, 2);
      rhs.col(0) = rs;
      rhs.col(1) = rs - Wh * us - arma::randn<arma::vec>(n) / arma::sqrt(omega);
      arma::mat sol = arma::solve(arma::trimatu(R), arma::solve(arma::trimatl(R.t()), rhs));
      arma::mat proj = Wh.t() * sol;
      h.mean_u = vah * lamh % proj.col(0);
      h.u = us + vah * lamh % proj.col(1);
      vah = h.draw_va(vah, nu, S);
    } else {
      for (int i = 0; i < n; i++)
        l[i] = positive[i] ? rtnorm(eta[i], 1, 0, R_PosInf) : rtnorm(eta[i], 1, R_NegInf, 0);
      h.draw(Wh.t() * l, vah, 1);
      vah = h.draw_va(vah, nu, S);
      rescale(l, h, vah, Xh * h.b + Wh * h.u, Xh.n_cols, nu, S);
    }
    gibbs(m, yt, vam, ve, it < burnin, nu, Sm);
    if (it >= burnin) {
      int k = it - burnin;
      acch += h.mean_u; accm += m.mean_u;
      double fh = arma::as_scalar(xb * h.b), fm = arma::as_scalar(xb * m.b) + ve / 2;
      arma::vec ah = Mh * h.u, am = Mp * m.u;
      for (int j = 0; j < nt; j++)
        comb[j] += occurrence(fh + ah[j], vah * cvh[j], logit, nodes, weights) *
                   std::exp(fm + am[j] + vam * cvp[j] / 2);
      kvah[k] = vah; kvam[k] = vam; kve[k] = ve;
      if (thin > 0 && (k + 1) % thin == 0) {
        keeph.col(k / thin) = Xh * h.b + Wh * h.u;
        arma::vec all(n);
        all.elem(ip) = Xp * m.b + Wp * m.u;
        if (iz.n_elem) all.elem(iz) = Xz * m.b + Mz * m.u +
          arma::sqrt(vam * cvz) % arma::randn<arma::vec>(iz.n_elem);
        keepm.col(k / thin) = all;
      }
    }
  }
  return List::create(_["exp_test"] = arma::vec(comb / nk),
                      _["ah_test"] = arma::vec(Mh * (acch / nk)),
                      _["amu_test"] = arma::vec(Mp * (accm / nk)),
                      _["vah"] = kvah, _["vamu"] = kvam, _["ve"] = kve,
                      _["eta_h"] = keeph, _["eta_mu"] = keepm);
}
