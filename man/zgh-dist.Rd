\name{zgh-dist}
\alias{dzgh}
\alias{pzgh}
\alias{qzgh}
\alias{rzgh}
\alias{vartheta_p}
\alias{zgh_weights}
\alias{rgig}
\title{Zero-Quantile Generalized Hyperbolic (Z-GH) and GIG Distributions}
\description{
Density, cumulative distribution function, random generation, deterministic
shift coefficient, and implicit robustness weights for the six canonical
zero-quantile generalized hyperbolic (Z-GH) distributions, plus an exact
\eqn{O(1)} C99 sampler for the generalized inverse Gaussian (GIG) mixing
distribution.
}
\usage{
vartheta_p(p, family = "zvg", nu = NULL)
dzgh(x, mu = 0, sigma = 1, p = 0.5, family = "zvg", nu = NULL, log = FALSE)
pzgh(q, mu = 0, sigma = 1, p = 0.5, family = "zvg", nu = NULL,
     lower.tail = TRUE, log.p = FALSE)
qzgh(prob, mu = 0, sigma = 1, p = 0.5, family = "zvg", nu = NULL,
     lower.tail = TRUE, log.p = FALSE)
rzgh(n, mu = 0, sigma = 1, p = 0.5, family = "zvg", nu = NULL)
zgh_weights(z, p = 0.5, family = "zvg", nu = NULL)
rgig(n, lambda, chi, psi)
}
\arguments{
  \item{p}{Skewness (quantile) parameter(s) strictly in \code{(0, 1)}.}
  \item{prob}{Numeric vector of probabilities for \code{qzgh}.}
  \item{x, q}{Numeric vectors of quantiles.}
  \item{z}{Numeric vector of standardized residuals.}
  \item{mu}{Numeric vector of locations.}
  \item{sigma}{Positive scalar scale parameter.}
  \item{family}{Z-GH subfamily: \code{"ald"}, \code{"zvg"}, \code{"zghst"},
    \code{"znig"}, \code{"zhd"}, or \code{"zgh_half"}.}
  \item{nu}{Positive shape parameter (degrees of freedom for \code{"zghst"};
    ignored for \code{"ald"}).}
  \item{log, log.p}{Logical; return values on the log scale?}
  \item{lower.tail}{Logical; if \code{TRUE}, return \eqn{P(X \le q)}.}
  \item{n}{Non-negative integer sample size.}
  \item{lambda}{Numeric GIG index parameter.}
  \item{chi, psi}{Non-negative numeric GIG parameters.}
}
\value{
Numeric vectors of shift coefficients, densities, probabilities, random
variates, or implicit robustness weights \eqn{\omega(z) = E[W^{-1} \mid z]}.
}
\references{
Barndorff-Nielsen, O. E. (1977). Exponentially decreasing distributions for
the logarithm of particle size. \emph{Proceedings of the Royal Society of
London. Series A}, 353(1674), 401--419.

Barndorff-Nielsen, O. E. (1997). Normal inverse Gaussian distributions and
stochastic volatility modelling. \emph{Scandinavian Journal of Statistics},
24(1), 1--13.

H\"ormann, W. and Leydold, J. (2014). Generating generalized inverse Gaussian
random variates. \emph{Statistics and Computing}, 24(4), 547--557.
}
\examples{
set.seed(1)
vartheta_p(c(0.1, 0.5, 0.9), family = "zvg", nu = 2.5)
dzgh(c(-1, 0, 1), p = 0.25, family = "zvg", nu = 2.5)
pzgh(0, p = 0.25, family = "zvg", nu = 2.5)
qzgh(c(0.1, 0.25, 0.9), p = 0.25, family = "zvg", nu = 2.5)
x <- rzgh(100, p = 0.25, family = "znig", nu = 1.5)
head(zgh_weights(x, p = 0.25, family = "znig", nu = 1.5))
head(rgig(50, lambda = 0.5, chi = 1, psi = 2))
}
\keyword{distribution}
