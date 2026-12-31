\name{ranef}
\alias{ranef}
\alias{ranef.qrMixed}
\alias{envelope}
\alias{envelope.qrMixed}
\title{Random Effects and Simulated Envelopes for qrMixed Models}
\description{
Generic extractors for subject-level conditional mean random effects and
parametric simulated envelopes of randomized quantile residuals.
}
\usage{
ranef(object, ...)
\method{ranef}{qrMixed}(object, condVar = FALSE, augFrame = FALSE, data = NULL, ...)

envelope(object, ...)
\method{envelope}{qrMixed}(object, B = 100L, level = 0.95, ...)
}
\arguments{
  \item{object}{A fitted \code{"qrMixed"} model object.}
  \item{condVar}{Logical; attach subject-specific conditional covariance
    matrices as \code{attr(., "postVar")} (array of dimension
    \code{q x q x n})?}
  \item{augFrame}{Logical; return a data frame augmenting random effects with
    subject-invariant covariates?}
  \item{data}{Optional original data frame used when \code{augFrame = TRUE}.}
  \item{B}{Integer number of simulated normal reference replicates.}
  \item{level}{Nominal pointwise coverage of the envelope.}
  \item{...}{Additional arguments passed to methods.}
}
\value{
\code{ranef} returns an \eqn{n \times q} matrix (or data frame when
\code{augFrame = TRUE}) of conditional mean random effects. \code{envelope}
returns a data frame with columns \code{theoretical}, \code{observed},
\code{lower}, \code{upper}, and \code{median}.
}
\references{
Dunn, P. K. and Smyth, G. K. (1996). Randomized quantile residuals.
\emph{Journal of Computational and Graphical Statistics}, 5(3), 236--244.

Pinheiro, J. C. and Bates, D. M. (2000). \emph{Mixed-Effects Models in S and
S-PLUS}. Springer, New York.
}
\examples{
set.seed(1)
n <- 15; ni <- 4; N <- n * ni
g <- rep(seq_len(n), each = ni)
x1 <- rnorm(N)
b <- rnorm(n, 0, 0.4)
y <- 1 + 0.8 * x1 + b[g] + rzgh(N, sigma = 0.4, p = 0.5, family = "zvg", nu = 2.5)
dat <- data.frame(y = y, x1 = x1, id = g)
fit <- qr_lmm(y ~ x1, random = ~ 1 | id, data = dat, p = 0.5,
              family = "zvg", max.iter = 40, m = 4, M.IS = 100)
head(ranef(fit, condVar = TRUE))
head(envelope(fit, B = 20))
}
\keyword{methods}
