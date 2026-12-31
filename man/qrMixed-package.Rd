\name{qrMixed-package}
\alias{qrMixed-package}
\alias{qrMixed}
\docType{package}
\title{Likelihood-Based Quantile Regression for Mixed-Effects Models}
\description{
Unified likelihood-based quantile regression for linear and nonlinear
mixed-effects models built on zero-quantile generalized hyperbolic (Z-GH)
error distributions. Implements the asymmetric Laplace (ALD), variance-gamma
(Z-VG), generalized hyperbolic skew-t (Z-GHST), normal inverse Gaussian
(Z-NIG), hyperbolic-dual (Z-HD), and GH(1/2) subfamilies, four random-effects
covariance structures (\code{pdSymm}, \code{pdDiag}, \code{pdIdent},
\code{pdCompSymm}), exact block Gibbs SAEM for LMMs, Gauss-Newton
preconditioned SAEM with an RPN bytecode virtual machine for NLMMs,
heavy-tailed Student-\eqn{t_5} importance sampling log-likelihoods, and
empirical Louis information standard errors, all in zero-dependency pure C99.
}
\author{
Christian E. Galarza \email{cgalarza88@gmail.com} and Victor H. Lachos
\email{hlachos@uconn.edu}.
}
\references{
Barndorff-Nielsen, O. E. (1997). Normal inverse Gaussian distributions and
stochastic volatility modelling. \emph{Scandinavian Journal of Statistics},
24(1), 1--13.

Delyon, B., Lavielle, M. and Moulines, E. (1999). Convergence of a stochastic
approximation version of the EM algorithm. \emph{The Annals of Statistics},
27(1), 94--128.

Dunn, P. K. and Smyth, G. K. (1996). Randomized quantile residuals.
\emph{Journal of Computational and Graphical Statistics}, 5(3), 236--244.

Galarza, C. E., Castro, L. M., Louzada, F. and Lachos, V. H. (2020). Quantile
regression for nonlinear mixed effects models: a likelihood based perspective.
\emph{Statistical Papers}, 61(3), 1281--1307.

Galarza, C. E., Lachos, V. H. and Bandyopadhyay, D. (2017). Quantile regression
in linear mixed models: a stochastic approximation EM approach. \emph{Statistics
and Its Interface}, 10(3), 471--482.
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
summary(fit)
}
\keyword{package}
