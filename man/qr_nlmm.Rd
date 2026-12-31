\name{qr_nlmm}
\alias{qr_nlmm}
\alias{qr_nlmm.default}
\alias{qr_nlmm.formula}
\title{Z-GH Quantile Regression for Nonlinear Mixed-Effects Models}
\description{
Fits a parametric quantile regression nonlinear mixed-effects model under the
zero-quantile generalized hyperbolic (Z-GH) family using a Gauss-Newton
preconditioned SAEM algorithm in pure C99 with an RPN bytecode virtual machine
and zero R callbacks.
}
\usage{
qr_nlmm(y, ...)

\method{qr_nlmm}{default}(y, x, groups, initial, exprNL, q = NULL,
        covar = NULL, p = 0.5, family = "zvg", covariance = "pdSymm",
        nu = NULL, estimate.nu = TRUE, nu.grid = NULL, max.iter = 2000L,
        m = 15L, c = 0.2, gn.steps = 2L, lm.damping = 1e-6, tol = 2e-4,
        M.IS = 2000L, verbose = TRUE, ...)

\method{qr_nlmm}{formula}(y, data, groups, initial, q = NULL, covar = NULL,
        p = 0.5, family = "zvg", covariance = "pdSymm", nu = NULL,
        estimate.nu = TRUE, nu.grid = NULL, max.iter = 2000L, m = 15L,
        c = 0.2, gn.steps = 2L, lm.damping = 1e-6, tol = 2e-4,
        M.IS = 2000L, verbose = TRUE, x_var = "x", ...)
}
\arguments{
  \item{y}{Numeric response vector or two-sided formula \code{response ~ exprNL}.}
  \item{x}{Primary numeric predictor vector.}
  \item{data}{Data frame containing the response, predictor \code{x}, and grouping column.}
  \item{groups}{Grouping vector, factor, or column name (for formula interface).}
  \item{initial}{Starting values for fixed effects \code{fixed[1..k]}.}
  \item{exprNL}{An \code{expression} or character string using \code{x},
    \code{fixed[j]}, \code{random[r]}, and optionally \code{covar[l]}.}
  \item{q}{Number of random effects (inferred from \code{exprNL} if \code{NULL}).}
  \item{covar}{Optional numeric matrix of additional covariates.}
  \item{p}{Numeric scalar or vector of skewness (quantile) parameters in \code{(0, 1)}.}
  \item{family}{Z-GH subfamily.}
  \item{covariance}{Random-effects covariance structure.}
  \item{nu}{Optional starting (or fixed) positive shape parameter.}
  \item{estimate.nu}{Logical; estimate \code{nu} via spline-grid SA?}
  \item{nu.grid}{Optional positive numeric grid for \code{nu}. If \code{NULL}, a family-specific
    default is used: 15 log-spaced points on [1, 40] (\code{"zvg"}), [1.5, 60]
    (\code{"zghst"}), or [0.05, 40] (\code{"znig"}, \code{"zhd"}). The estimate is
    restricted to the range of the grid. When it lies at an end of the grid,
    \code{summary} prints a note, the component \code{nu.boundary} of the fit is
    \code{"lower"} or \code{"upper"}, and the standard error of \code{nu} is not
    valid; refit with a wider grid. For \code{"zghst"}, avoid values below 0.5,
    for which the zero-quantile constraint loses numerical accuracy.}
  \item{max.iter}{Maximum SAEM iterations. Fits usually stop earlier, when \code{tol} is met.}
  \item{m}{Number of MH draws per subject per iteration.}
  \item{c}{Fraction of \code{max.iter} used as Phase-1 iterations without memory.}
  \item{gn.steps}{Number of Gauss-Newton proposal iterations.}
  \item{lm.damping}{Levenberg-Marquardt damping parameter.}
  \item{tol}{Relative convergence tolerance checked in Phase 2.}
  \item{M.IS}{Number of Student-\eqn{t_5} importance sampling draws.}
  \item{verbose}{Logical; display a text progress bar for multi-quantile fits?}
  \item{x_var}{Optional character name of the primary predictor column in
    \code{data} (default \code{"x"}).}
  \item{...}{Additional arguments (unused; unrecognized arguments raise an error).}
}
\value{
An object of class \code{"qrMixed"} (or \code{"qrMixed_list"} when
\code{length(p) > 1}).
}
\references{
Delyon, B., Lavielle, M. and Moulines, E. (1999). Convergence of a stochastic
approximation version of the EM algorithm. \emph{The Annals of Statistics},
27(1), 94--128.

Galarza, C. E., Castro, L. M., Louzada, F. and Lachos, V. H. (2020). Quantile
regression for nonlinear mixed effects models: a likelihood based perspective.
\emph{Statistical Papers}, 61(3), 1281--1307.

Kuhn, E. and Lavielle, M. (2004). Coupling a stochastic approximation version
of EM with an MCMC procedure. \emph{ESAIM: Probability and Statistics}, 8,
115--131.
}
\examples{
set.seed(123)
n <- 20; ni <- 5; N <- n * ni
g <- rep(seq_len(n), each = ni)
t_grid <- rep(seq(0.5, 4, length.out = ni), n)
b <- rnorm(n, 0, 0.3)
y <- (5 + b[g]) * exp(-0.4 * t_grid) + rzgh(N, sigma = 0.25, p = 0.5, family = "zvg", nu = 2.5)
expr <- expression((fixed[1] + random[1]) * exp(-fixed[2] * x))
fit <- qr_nlmm(y, x = t_grid, groups = g, initial = c(5, 0.4), exprNL = expr,
               p = 0.5, family = "zvg", max.iter = 60, m = 5, M.IS = 200)
print(fit)
}
\keyword{models}
\keyword{nonlinear}
