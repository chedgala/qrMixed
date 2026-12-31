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
\method{coef}{qrMixed}(object, ...)
\method{vcov}{qrMixed}(object, ...)
\method{fitted}{qrMixed}(object, ...)
\method{residuals}{qrMixed}(object, type = c("raw", "quantile"), ...)
\method{predict}{qrMixed}(object, newdata = NULL, level = c("subject", "population"), ...)
\method{logLik}{qrMixed}(object, ...)
\method{AIC}{qrMixed}(object, ..., k = 2)
\method{BIC}{qrMixed}(object, ...)
\method{extractAIC}{qrMixed}(fit, scale, k = 2, ...)
\method{nobs}{qrMixed}(object, ...)
\method{anova}{qrMixed}(object, ...)
\method{plot}{qrMixed}(x, type = c("convergence", "weights", "envelope",
                       "residuals", "qq_ranef", "curves"),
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
  \item{type}{Residual type (\code{"raw"} or \code{"quantile"}) or plot type
    (\code{"convergence"}, \code{"weights"}, \code{"envelope"},
    \code{"residuals"}, \code{"qq_ranef"}, or \code{"curves"} for
    \code{qrMixed}; \code{"profiles"}, \code{"curves"}, \code{"subjects"}, or
    \code{"aic"} for \code{qrMixed_list}).}
  \item{ids}{Optional subject identifiers for \code{type = "subjects"}.}
  \item{n.subjects}{Maximum number of subjects for \code{type = "subjects"}.}
  \item{x_var}{Optional horizontal-axis variable for LMM \code{type = "subjects"}.}
  \item{label.id}{Logical; label influential subject IDs on weight plots?}
  \item{engine}{Graphics backend: \code{"auto"}, \code{"base"}, or
    \code{"ggplot2"}.}
  \item{newdata}{Optional data frame for out-of-sample prediction.}
  \item{level}{Prediction level: \code{"subject"} or \code{"population"}.}
  \item{k}{Penalty per parameter for information criteria.}
  \item{scale}{Unused; present for generic compatibility.}
  \item{...}{Additional models or graphical parameters.}
}
\value{
Standard return values matching base R modeling generics.
}
\keyword{methods}
