\name{methods-qrMixed}
\alias{print.qrMixed}
\alias{summary.qrMixed}
\alias{print.summary.qrMixed}
\alias{coef.qrMixed}
\alias{vcov.qrMixed}
\alias{fitted.qrMixed}
\alias{residuals.qrMixed}
\alias{predict.qrMixed}
\alias{logLik.qrMixed}
\alias{AIC.qrMixed}
\alias{BIC.qrMixed}
\alias{extractAIC.qrMixed}
\alias{nobs.qrMixed}
\alias{anova.qrMixed}
\alias{plot.qrMixed}
\alias{print.qrMixed_list}
\alias{coef.qrMixed_list}
\alias{plot.qrMixed_list}
\alias{fixef}
\alias{fixef.qrMixed}
\alias{fixef.qrMixed_list}
\alias{terms.qrMixed}
\alias{formula.qrMixed}
\alias{formula.qrMixed_list}
\alias{simulate.qrMixed}
\alias{getCall.qrMixed_list}
\alias{update.qrMixed}
\alias{update.qrMixed_list}
\title{S3 Methods for qrMixed Objects}
\description{
Standard printing, summary, extraction, prediction, model-comparison, and
diagnostic plotting methods for objects of class \code{"qrMixed"} and
\code{"qrMixed_list"}.
}
\usage{
\method{print}{qrMixed}(x, digits = 4L, ...)
\method{summary}{qrMixed}(object, ...)
\method{print}{summary.qrMixed}(x, digits = 4L, ...)
\method{coef}{qrMixed}(object, level = 0, ...)
fixef(object, ...)
\method{fixef}{qrMixed}(object, ...)
\method{fixef}{qrMixed_list}(object, ...)
\method{vcov}{qrMixed}(object, ...)
\method{fitted}{qrMixed}(object, level = "subject", ...)
\method{residuals}{qrMixed}(object, type = c("raw", "quantile", "pearson"),
          level = "subject", ...)
\method{predict}{qrMixed}(object, newdata = NULL, level = "subject", ...)
\method{terms}{qrMixed}(x, type = c("fixed", "random"), ...)
\method{formula}{qrMixed}(x, type = c("fixed", "random"), ...)
\method{formula}{qrMixed_list}(x, type = c("fixed", "random"), ...)
\method{simulate}{qrMixed}(object, nsim = 1, seed = NULL, ...)
\method{getCall}{qrMixed_list}(x, ...)
\method{update}{qrMixed}(object, formula., ..., evaluate = TRUE)
\method{update}{qrMixed_list}(object, formula., ..., evaluate = TRUE)
\method{logLik}{qrMixed}(object, ...)
\method{AIC}{qrMixed}(object, ..., k = 2)
\method{BIC}{qrMixed}(object, ...)
\method{extractAIC}{qrMixed}(fit, scale, k = 2, ...)
\method{nobs}{qrMixed}(object, ...)
\method{anova}{qrMixed}(object, ...)
\method{plot}{qrMixed}(x, type = c("convergence", "weights", "envelope",
                       "residuals", "qq_ranef", "ranef", "curves"),
                     label.id = TRUE,
                     engine = c("auto", "base", "ggplot2"), ...)
\method{print}{qrMixed_list}(x, digits = 4L, ...)
\method{coef}{qrMixed_list}(object, ...)
\method{plot}{qrMixed_list}(x, type = c("profiles", "curves", "subjects", "aic"),
                          ids = NULL, n.subjects = 12L, x_var = NULL,
                          engine = c("auto", "base", "ggplot2"), ...)
}
\arguments{
  \item{x, object, fit}{A fitted \code{"qrMixed"} or \code{"qrMixed_list"} object.}
  \item{digits}{Number of decimal digits to print.}
  \item{type}{Residual type (\code{"raw"}, \code{"quantile"}, or
    \code{"pearson"}), formula/terms component (\code{"fixed"} or
    \code{"random"}), or plot type (\code{"convergence"}, \code{"weights"},
    \code{"envelope"}, \code{"residuals"}, \code{"qq_ranef"}, \code{"ranef"},
    or \code{"curves"} for \code{qrMixed}; \code{"profiles"}, \code{"curves"},
    \code{"subjects"}, or \code{"aic"} for \code{qrMixed_list}). In the
    \code{"profiles"} plot, every coefficient has its own vertical scale, chosen
    so that the average height of the confidence bands is the same in all panels.}
  \item{nsim}{Positive integer number of simulated response vectors to return.}
  \item{seed}{Optional random seed for \code{simulate}; restores the global
    RNG state on exit following \code{stats::simulate.lm}.}
  \item{formula.}{Optional formula update specification passed to
    \code{\link[stats]{update.formula}}.}
  \item{evaluate}{Logical; if \code{TRUE}, evaluate the updated call, else
    return the unevaluated call.}
  \item{ids}{Optional subject identifiers for \code{type = "subjects"}.}
  \item{n.subjects}{Maximum number of subjects for \code{type = "subjects"}.}
  \item{x_var}{Optional horizontal-axis variable for LMM \code{type = "subjects"}.}
  \item{label.id}{Logical; label influential subject IDs on weight plots?}
  \item{engine}{Graphics backend: \code{"auto"}, \code{"base"}, or
    \code{"ggplot2"}.}
  \item{newdata}{Optional data frame for out-of-sample prediction.}
  \item{level}{Prediction/extraction level: \code{"subject"} (\code{1}) or
    \code{"population"} (\code{0}).}
  \item{k}{Penalty per parameter for information criteria.}
  \item{scale}{Unused; present for generic compatibility.}
  \item{...}{Additional models or graphical parameters.}
}
\value{
Standard return values matching base R modeling generics. \code{fixef} returns
the fixed-effect vector (or matrix for \code{"qrMixed_list"});
\code{simulate} returns a data frame with \code{nsim} columns (\code{sim_1},
\dots) and a \code{"seed"} attribute.
}
\references{
Dunn, P. K. and Smyth, G. K. (1996). Randomized quantile residuals.
\emph{Journal of Computational and Graphical Statistics}, 5(3), 236--244.

Galarza, C. E., Lachos, V. H. and Bandyopadhyay, D. (2017). Quantile regression
in linear mixed models: a stochastic approximation EM approach. \emph{Statistics
and Its Interface}, 10(3), 471--482.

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
fixef(fit)
formula(fit)
terms(fit)
head(residuals(fit, type = "quantile"))
head(simulate(fit, nsim = 2, seed = 42))
fit25 <- update(fit, p = 0.25)
coef(fit25)
logLik(fit)
AIC(fit, fit25)
}
\keyword{methods}
