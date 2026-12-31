\name{qr_lmm}
\alias{qr_lmm}
\alias{qr_lmm.default}
\alias{qr_lmm.formula}
\title{Z-GH Quantile Regression for Linear Mixed-Effects Models}
\description{
Fits a parametric quantile regression linear mixed-effects model under the
zero-quantile generalized hyperbolic (Z-GH) family using an exact block Gibbs
SAEM algorithm implemented in zero-dependency pure C99.
}
\usage{
qr_lmm(y, ...)

\method{qr_lmm}{default}(y, x, z, groups, p = 0.5, family = "zvg",
       covariance = "pdSymm", nu = NULL, estimate.nu = TRUE, nu.grid = NULL,
       max.iter = 2000L, m = 15L, c = 0.2, n.chains = NULL, tol = 1e-4,
       M.IS = 2000L, verbose = TRUE, ...)

\method{qr_lmm}{formula}(y, random, data, p = 0.5, family = "zvg",
       covariance = "pdSymm", nu = NULL, estimate.nu = TRUE, nu.grid = NULL,
       max.iter = 2000L, m = 15L, c = 0.2, n.chains = NULL, tol = 1e-4,
       M.IS = 2000L, verbose = TRUE, ...)
}
\arguments{
  \item{y}{Numeric response vector or fixed-effects model formula.}
  \item{x}{Fixed-effects design matrix.}
  \item{z}{Random-effects design matrix.}
  \item{groups}{Grouping vector or factor identifying subjects.}
  \item{random}{One-sided formula of the form \code{~ terms | group}.}
  \item{data}{Data frame containing variables referenced in the formulas.}
  \item{p}{Numeric scalar or vector of skewness (quantile) parameters in \code{(0, 1)}.}
  \item{family}{Z-GH subfamily: \code{"ald"}, \code{"zvg"}, \code{"zghst"},
    \code{"znig"}, \code{"zhd"}, or \code{"zgh_half"}.}
  \item{covariance}{Random-effects covariance structure: \code{"pdSymm"},
    \code{"pdDiag"}, \code{"pdIdent"}, or \code{"pdCompSymm"}.}
  \item{nu}{Optional starting (or fixed) positive shape parameter.}
  \item{estimate.nu}{Logical; estimate \code{nu} via spline-grid stochastic approximation?}
  \item{nu.grid}{Optional numeric vector of positive grid points for \code{nu}. If \code{NULL}, a family-specific
    default is used: 15 log-spaced points on [1, 40] (\code{"zvg"}), [1.5, 60]
    (\code{"zghst"}), or [0.05, 40] (\code{"znig"}, \code{"zhd"}). The estimate is
    restricted to the range of the grid. When it lies at an end of the grid,
    \code{summary} prints a note, the component \code{nu.boundary} of the fit is
    \code{"lower"} or \code{"upper"}, and the standard error of \code{nu} is not
    valid; refit with a wider grid. For \code{"zghst"}, avoid values below 0.5,
    for which the zero-quantile constraint loses numerical accuracy.}
  \item{max.iter}{Maximum SAEM iterations. Fits usually stop earlier, when \code{tol} is met.}
  \item{m}{Number of Gibbs draws per chain per iteration.}
  \item{c}{Fraction of \code{max.iter} used as Phase-1 iterations without memory.}
  \item{n.chains}{Number of persistent parallel chains.}
  \item{tol}{Relative convergence tolerance checked in Phase 2.}
  \item{M.IS}{Number of Student-\eqn{t_5} importance sampling draws for log-likelihood.}
  \item{verbose}{Logical; display a text progress bar for multi-quantile fits?}
  \item{...}{Additional arguments (unused; unrecognized arguments raise an error).}
}
\value{
An object of class \code{"qrMixed"} when \code{length(p) == 1}, or a list of
class \code{"qrMixed_list"} of length \code{length(p)} otherwise.
}
\references{
Barndorff-Nielsen, O. E. (1997). Normal inverse Gaussian distributions and
stochastic volatility modelling. \emph{Scandinavian Journal of Statistics},
24(1), 1--13.

Delyon, B., Lavielle, M. and Moulines, E. (1999). Convergence of a stochastic
approximation version of the EM algorithm. \emph{The Annals of Statistics},
27(1), 94--128.

Galarza, C. E., Lachos, V. H. and Bandyopadhyay, D. (2017). Quantile regression
in linear mixed models: a stochastic approximation EM approach. \emph{Statistics
and Its Interface}, 10(3), 471--482.
}
\examples{
set.seed(123)
n <- 25; ni <- 4; N <- n * ni
g <- rep(seq_len(n), each = ni)
x1 <- rnorm(N)
t_s <- rep(seq(-1, 1, length.out = ni), n)
b <- rnorm(n, 0, 0.5)
y <- 1 + 0.8 * x1 + b[g] + rzgh(N, sigma = 0.5, p = 0.5, family = "zvg", nu = 2.5)
dat <- data.frame(y = y, x1 = x1, t_s = t_s, id = g)
fit <- qr_lmm(y ~ x1, random = ~ 1 | id, data = dat, p = 0.5,
              family = "zvg", covariance = "pdSymm",
              max.iter = 60, m = 5, M.IS = 200)
summary(fit)
}
\keyword{models}
\keyword{regression}
