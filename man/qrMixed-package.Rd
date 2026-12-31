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
\keyword{package}
