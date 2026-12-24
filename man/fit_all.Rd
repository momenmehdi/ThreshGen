\name{fit_all}
\alias{fit_all}
\title{Fit the linear, threshold, hurdle and Tobit genomic models}
\description{
Fits every model to one training set and predicts the validation individuals.
Records are zero or positive; zeros may be of any share that leaves at least 20
positive training records.
}
\usage{
fit_all(y, G, X, tr, te, y_full = NULL, link = c("logit", "probit"),
        grp = rep(1, length(y)), xb = colMeans(X), r = rotate_G(G, tr, te),
        nIter = 12000, burnin = 2000, thin = 0, constants = NULL,
        indicator = FALSE, prior = c("data", "submitted"))
}
\arguments{
\item{y}{records, zero or positive.}
\item{G}{genomic relationship matrix of all individuals. It must be positive definite.}
\item{X}{fixed-effect design matrix, including the intercept.}
\item{tr, te}{row numbers of the training and validation individuals.}
\item{y_full}{complete records without zeros, if known. Adds the model \code{complete}.}
\item{link}{link of the occurrence part of the hurdle model.}
\item{grp}{class, such as sex, within which the smallest positive record is found.}
\item{xb}{fixed-effect row at which phenotypes are predicted.}
\item{r}{result of \code{rotate_G}, if already computed.}
\item{nIter, burnin}{iterations in total and discarded.}
\item{thin}{if above 0, keep every \code{thin}-th draw for \code{fit_checks}.}
\item{constants}{named constants c of additional linear models for log(y + c).}
\item{indicator}{also fit a linear model to the zero or nonzero record.}
\item{prior}{scale of the variance priors of log records: \code{"data"} scales it to
the records, \code{"submitted"} fixes it at 1.}
}
\value{
A list with one element per model: \code{A_const} (linear, log(y + 0.5)),
\code{A_floor} (linear, zeros at the smallest positive record), \code{A_missing}
(linear, zeros as missing), \code{B} (threshold), \code{C} (hurdle) and \code{D}
(Tobit). Each has \code{a_int} and \code{a_occ} (predicted breeding values for
intensity and occurrence), \code{exp} (expected phenotype), \code{chains}
(variance components and heritabilities) and \code{sec} (seconds).
}
\examples{
set.seed(1)
n <- 120
Z <- scale(matrix(rbinom(n * 300, 2, 0.4), n))
G <- tcrossprod(Z) / ncol(Z) + diag(0.05, n)
X <- cbind(1, rbinom(n, 1, 0.5))
a <- as.numeric(Z \%*\% rnorm(300, 0, 0.02))
y <- exp(0.5 + a + rnorm(n, 0, 0.4))
y[y < quantile(y, 0.3)] <- 0                      # lowest 30 percent are zero
f <- fit_all(y, G, X, tr = 1:90, te = 91:n, nIter = 300, burnin = 100)
sapply(f, function(m) cor(m$exp, a[91:n]))
}
