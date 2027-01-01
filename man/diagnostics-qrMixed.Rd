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
\alias{print.VarCorr.qrMixed}
\alias{intervals}
\alias{intervals.qrMixed}
\alias{print.intervals.qrMixed}
\alias{isSingular}
\alias{isSingular.qrMixed}
\alias{isSingular.qrMixed_list}
\alias{ngrps}
\alias{ngrps.qrMixed}
\alias{ngrps.qrMixed_list}
\alias{getVarCov}
\alias{getVarCov.qrMixed}
\alias{predint}
\alias{predint.qrMixed}
\alias{print.predint.qrMixed}
\alias{plot_ranef}
\alias{ACF}
\alias{ACF.qrMixed}
\alias{print.ACF.qrMixed}
\alias{plot.ACF.qrMixed}
\alias{plot_profiles}
\alias{boot_qrMixed}
\alias{print.boot.qrMixed}
\alias{summary.boot.qrMixed}
\alias{print.summary.boot.qrMixed}
\alias{confint.boot.qrMixed}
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
VarCorr(x, sigma = 1, ...)
\method{VarCorr}{qrMixed}(x, sigma = 1, ...)
\method{print}{VarCorr.qrMixed}(x, digits = 4L, ...)
intervals(object, level = 0.95, ...)
\method{intervals}{qrMixed}(object, level = 0.95, which = c("all", "fixed", "var-cov"), ...)
\method{print}{intervals.qrMixed}(x, digits = 4L, ...)
isSingular(x, tol = 1e-4)
\method{isSingular}{qrMixed}(x, tol = 1e-4)
\method{isSingular}{qrMixed_list}(x, tol = 1e-4)
ngrps(object, ...)
\method{ngrps}{qrMixed}(object, ...)
\method{ngrps}{qrMixed_list}(object, ...)
getVarCov(obj, ...)
\method{getVarCov}{qrMixed}(obj, individuals = 1L,
          type = c("random.effects", "marginal", "conditional"), ...)
predint(object, ...)
\method{predint}{qrMixed}(object, level = 0.95, ...)
\method{print}{predint.qrMixed}(x, digits = 4L, n = 12L, ...)
plot_ranef(object, level = 0.95, engine = c("auto", "base", "ggplot2"), ...)
ACF(object, maxLag, ...)
\method{ACF}{qrMixed}(object, maxLag, resType = c("quantile", "pearson", "raw"), ...)
\method{print}{ACF.qrMixed}(x, digits = 4L, ...)
\method{plot}{ACF.qrMixed}(x, alpha = 0.05, engine = c("auto", "base", "ggplot2"), ...)
plot_profiles(data, y, x = NULL, groups = NULL, facet = NULL,
              boxplots = FALSE, n.bins = 8L, probs = c(0.10, 0.50, 0.90),
              engine = c("auto", "base", "ggplot2"), ...)
boot_qrMixed(object, B = 100L, type = c("parametric", "cluster"),
             level = 0.95, seed = NULL, max.iter = NULL, verbose = TRUE)
\method{print}{boot.qrMixed}(x, digits = 4L, ...)
\method{summary}{boot.qrMixed}(object, level = object$level, ...)
\method{print}{summary.boot.qrMixed}(x, digits = 4L, ...)
\method{confint}{boot.qrMixed}(object, parm, level = object$level,
        type = c("percentile", "normal"), ...)
\method{confint}{qrMixed}(object, parm, level = 0.95, ...)
\method{sigma}{qrMixed}(object, ...)
\method{envelope}{qrMixed_list}(object, B = 100L, level = 0.95, ...)
}
\arguments{
  \item{y}{Response vector or formula passed to \code{\link{qr_lmm}} or \code{\link{qr_nlmm}}.}
  \item{...}{Additional arguments forwarded to the underlying fitting or plotting method.}
  \item{families}{Character vector of Z-GH subfamily names.}
  \item{model}{Character string: \code{"lmm"} or \code{"nlmm"}.}
  \item{object, x, obj}{A fitted \code{qrMixed} or \code{qrMixed_list} object.}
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
  \item{type}{Plot, covariance, residual, or bootstrap type depending on the function.}
  \item{nu}{Optional named vector of shape parameters.}
  \item{z.range}{Optional numeric range of length 2.}
  \item{engine}{Graphics backend: \code{"auto"}, \code{"base"}, or \code{"ggplot2"}.}
  \item{covar}{Logical; include an additive genotype/group shift \code{fixed[4] * covar[1]} on the logistic asymptote?}
  \item{q}{Integer number of random effects for \code{nlmm_logistic} (\code{2} or \code{3}).}
  \item{sigma}{Optional scale factor included for compatibility with
    \code{nlme::VarCorr}; ignored by \code{VarCorr.qrMixed}.}
  \item{parm}{Optional parameter names or indices for \code{confint}.}
  \item{level}{Confidence, prediction, or envelope level in \code{(0, 1)}.}
  \item{which}{Subset of intervals: \code{"all"}, \code{"fixed"}, or \code{"var-cov"}.}
  \item{digits}{Number of decimal digits to print.}
  \item{n}{Maximum number of rows to print for \code{predint.qrMixed}.}
  \item{individuals}{Integer indices or character IDs for \code{getVarCov}.}
  \item{maxLag}{Optional maximum lag for \code{ACF}.}
  \item{resType}{Residual type for \code{ACF}: \code{"quantile"}, \code{"pearson"}, or \code{"raw"}.}
  \item{alpha}{Significance level for white-noise ACF bands.}
  \item{data}{Data frame containing longitudinal observations for \code{plot_profiles}.}
  \item{groups}{Grouping/subject column name for \code{plot_profiles}.}
  \item{facet}{Optional faceting column name for \code{plot_profiles}.}
  \item{boxplots}{Logical; overlay time-binned boxplots in \code{plot_profiles}?}
  \item{n.bins}{Maximum number of bins when \code{x} has more than 12 unique values.}
  \item{seed}{Optional integer seed for \code{boot_qrMixed}.}
  \item{max.iter}{Optional SAEM iteration cap per bootstrap replicate.}
  \item{verbose}{Logical; show a text progress bar during \code{boot_qrMixed}?}
}
\value{
Comparison helpers return objects of class \code{"qrMixed_compare"}, whose
\code{plot} method draws the residual envelope of each fit, in one row for up to
three fits and in two rows otherwise (use its argument \code{ncol} to change it);
\code{influence_subjects} and \code{marginal_quantiles} return data frames;
\code{check_crossing} returns a list summarizing violations;
\code{boot_qrMixed} returns an object of class \code{"boot.qrMixed"}, where
\code{n.success} counts the refits that were completed, \code{converged} flags
the refits that met the tolerance before \code{max.iter}, and \code{n.converged}
counts them (all completed refits are used, with the \code{nu.grid} and
\code{tol} of the original fit); and
\code{VarCorr} returns a list with \code{Psi}, \code{sd}, \code{cor}, and \code{structure}.
}
\references{
Dunn, P. K. and Smyth, G. K. (1996). Randomized quantile residuals.
\emph{Journal of Computational and Graphical Statistics}, 5(3), 236--244.

Galarza, C. E., Castro, L. M., Louzada, F. and Lachos, V. H. (2020). Quantile
regression for nonlinear mixed effects models: a likelihood based perspective.
\emph{Statistical Papers}, 61(3), 1281--1307.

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
VarCorr(fit)
intervals(fit)
isSingular(fit)
ngrps(fit)
head(predint(fit))
ACF(fit, maxLag = 3)
confint(fit)
sigma(fit)
head(influence_subjects(fit))
nlmm_logistic()
}
\seealso{\code{\link{qr_lmm}}, \code{\link{qr_nlmm}}, \code{\link{dzgh}}}
