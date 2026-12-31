\name{diagnostics-qrMixed}
\alias{compare_families}
\alias{compare_covariances}
\alias{print.qrMixed_compare}
\alias{plot.qrMixed_compare}
\alias{influence_subjects}
\alias{check_crossing}
\alias{marginal_quantiles}
\alias{subject_curves}
\alias{plot_convergence}
\alias{print.qrMixed_subjects}
\alias{plot.qrMixed_subjects}
\alias{plot_zgh}
\alias{nlmm_logistic}
\alias{nlmm_biexp}
\alias{nlmm_asymp}
\alias{VarCorr}
\alias{VarCorr.qrMixed}
\alias{confint.qrMixed}
\alias{sigma.qrMixed}
\alias{summary.qrMixed_list}
\alias{print.summary.qrMixed_list}
\alias{confint.qrMixed_list}
\alias{logLik.qrMixed_list}
\alias{AIC.qrMixed_list}
\alias{BIC.qrMixed_list}
\alias{envelope.qrMixed_list}
\title{Model Comparison, Influence, Crossing, and Visualization Helpers for \pkg{qrMixed}}
\description{
High-level user-facing helpers for comparing competing Z-GH error families and
random-effects covariance structures, identifying outlying subjects, detecting
quantile crossing, simulating marginal predictive quantiles, exploring Z-GH
densities/weights/influence functions, and constructing common mechanistic
NLMM expressions.
}
\usage{
compare_families(y, ..., families = c("ald", "zvg", "zghst", "znig"),
                 model = c("lmm", "nlmm"))
compare_covariances(object,
                    structures = c("pdSymm", "pdDiag", "pdIdent", "pdCompSymm"))
influence_subjects(object, weight.prob = 0.05, mahal.prob = 0.95)
check_crossing(object, newdata = NULL, tol = 1e-6)
marginal_quantiles(object, newdata = NULL, probs = c(0.10, 0.50, 0.90),
                   B = 1000L)
subject_curves(object, ids = NULL, n.subjects = 12L, x_var = NULL, n.grid = 60L)
plot_convergence(object, p = NULL, engine = c("auto", "base", "ggplot2"), ...)
plot_zgh(p = c(0.10, 0.50, 0.90),
         families = c("normal", "ald", "zvg", "zghst", "znig", "zhd"),
         type = c("density", "weights", "influence"),
         nu = NULL, z.range = NULL, engine = c("auto", "base", "ggplot2"))
nlmm_logistic(covar = FALSE, q = 2L)
nlmm_biexp()
nlmm_asymp()
VarCorr(x, ...)
\method{VarCorr}{qrMixed}(x, ...)
\method{confint}{qrMixed}(object, parm, level = 0.95, ...)
\method{sigma}{qrMixed}(object, ...)
\method{envelope}{qrMixed_list}(object, B = 100L, level = 0.95, ...)
}
\arguments{
  \item{y}{Response vector or formula passed to \code{\link{qr_lmm}} or \code{\link{qr_nlmm}}.}
  \item{...}{Additional arguments forwarded to the underlying fitting or plotting method.}
  \item{families}{Character vector of Z-GH subfamily names.}
  \item{model}{Character string: \code{"lmm"} or \code{"nlmm"}.}
  \item{object, x}{A fitted \code{qrMixed} or \code{qrMixed_list} object.}
  \item{structures}{Character vector of covariance structures to compare.}
  \item{weight.prob}{Lower quantile threshold for average implicit weights.}
  \item{mahal.prob}{Upper chi-square probability threshold for squared Mahalanobis distances.}
  \item{newdata}{Optional data frame for predictions or crossing checks.}
  \item{tol}{Numeric crossing tolerance.}
  \item{probs}{Numeric vector of marginal quantile probabilities in \code{(0, 1)}.}
  \item{B}{Number of Monte Carlo draws.}
  \item{ids}{Optional vector of subject identifiers to display in
    \code{subject_curves()}.}
  \item{n.subjects}{Maximum number of subjects selected automatically when
    \code{ids} is \code{NULL} (use \code{Inf} for all subjects).}
  \item{x_var}{Optional numeric vector or column name giving the primary
    horizontal-axis variable for LMM subject plots.}
  \item{n.grid}{Number of grid points per subject curve for NLMM fits.}
  \item{p}{Numeric vector of quantile levels in \code{(0, 1)} (scalar when
    selecting a fit in \code{plot_convergence()}).}
  \item{type}{Plot type: \code{"density"}, \code{"weights"}, or \code{"influence"}.}
  \item{nu}{Optional named vector of shape parameters.}
  \item{z.range}{Optional numeric range of length 2.}
  \item{engine}{Graphics backend: \code{"auto"}, \code{"base"}, or \code{"ggplot2"}.}
  \item{covar}{Logical; include an additive genotype/group shift \code{fixed[4] * covar[1]} on the logistic asymptote?}
  \item{q}{Integer number of random effects for \code{nlmm_logistic} (\code{2} or \code{3}).}
  \item{parm}{Optional parameter names or indices for \code{confint}.}
  \item{level}{Confidence level for Wald intervals.}
}
\value{
Comparison helpers return objects of class \code{"qrMixed_compare"};
\code{influence_subjects} and \code{marginal_quantiles} return data frames;
\code{check_crossing} returns a list summarizing violations; and
\code{VarCorr} returns a list with \code{Psi}, \code{sd}, \code{cor}, and \code{structure}.
}
\seealso{\code{\link{qr_lmm}}, \code{\link{qr_nlmm}}, \code{\link{dzgh}}}
