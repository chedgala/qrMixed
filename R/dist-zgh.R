# Exported distribution functions for the Zero-Quantile Generalized Hyperbolic
# (Z-GH) class and the Generalized Inverse Gaussian (GIG) mixing distribution.

#' Deterministic Shift Coefficient for Z-GH Distributions
#'
#' Computes the deterministic shift coefficient \eqn{\vartheta_p(\nu) = F_R^{-1}(1 - p)}
#' that places the \eqn{p}th quantile of a zero-quantile generalized hyperbolic
#' (Z-GH) error distribution at zero.
#'
#' @param p Numeric vector of skewness (quantile) parameters in \code{(0, 1)}.
#' @param family Character string naming the Z-GH subfamily: one of
#'   \code{"ald"}, \code{"zvg"}, \code{"zghst"}, \code{"znig"}, \code{"zhd"},
#'   or \code{"zgh_half"}.
#' @param nu Positive numeric scalar or vector of shape parameters (ignored
#'   for \code{"ald"}).
#' @return Numeric vector of deterministic shift coefficients.
#' @export
vartheta_p <- function(p, family = "zvg", nu = NULL) {
  p <- .validate_prob(p)
  fm <- .match_family(family)
  if (is.null(nu)) nu <- .default_nu(fm$name)
  if (!is.numeric(nu) || length(nu) < 1L || anyNA(nu) || any(nu <= 0)) {
    stop("'nu' must contain positive finite values.", call. = FALSE)
  }
  .Call(C_qrmixed_vartheta_p, fm$code, p, as.double(nu))
}

#' Density of the Zero-Quantile Generalized Hyperbolic Distribution
#'
#' @param x Numeric vector of quantiles.
#' @param mu Numeric vector of locations (recycled as needed).
#' @param sigma Positive numeric scale parameter.
#' @param p Skewness (quantile) parameter in \code{(0, 1)}.
#' @param family Character string naming the Z-GH subfamily.
#' @param nu Positive shape parameter (ignored for \code{"ald"}).
#' @param log Logical; if \code{TRUE}, log-densities are returned.
#' @return Numeric vector of densities (or log-densities).
#' @export
dzgh <- function(x, mu = 0, sigma = 1, p = 0.5, family = "zvg",
                 nu = NULL, log = FALSE) {
  if (!is.numeric(x)) stop("'x' must be numeric.", call. = FALSE)
  if (!is.numeric(mu)) stop("'mu' must be numeric.", call. = FALSE)
  if (!is.numeric(sigma) || length(sigma) != 1L || is.na(sigma) || sigma <= 0) {
    stop("'sigma' must be a single positive number.", call. = FALSE)
  }
  p <- .validate_prob(p)
  if (length(p) != 1L) stop("'p' must be a scalar.", call. = FALSE)
  fm <- .match_family(family)
  if (is.null(nu)) nu <- .default_nu(fm$name)
  if (!is.numeric(nu) || length(nu) != 1L || is.na(nu) || nu <= 0) {
    stop("'nu' must be a single positive number.", call. = FALSE)
  }
  .Call(C_qrmixed_dzgh, as.double(x), as.double(mu), as.double(sigma),
        p, fm$code, as.double(nu), isTRUE(log))
}

#' Cumulative Distribution Function of the Z-GH Distribution
#'
#' @param q Numeric vector of quantiles.
#' @param mu Numeric vector of locations.
#' @param sigma Positive numeric scale parameter.
#' @param p Skewness (quantile) parameter in \code{(0, 1)}.
#' @param family Character string naming the Z-GH subfamily.
#' @param nu Positive shape parameter (ignored for \code{"ald"}).
#' @param lower.tail Logical; if \code{TRUE}, probabilities are \eqn{P(X \le q)}.
#' @param log.p Logical; if \code{TRUE}, probabilities are returned on the log scale.
#' @return Numeric vector of probabilities.
#' @export
pzgh <- function(q, mu = 0, sigma = 1, p = 0.5, family = "zvg",
                 nu = NULL, lower.tail = TRUE, log.p = FALSE) {
  if (!is.numeric(q)) stop("'q' must be numeric.", call. = FALSE)
  if (!is.numeric(mu)) stop("'mu' must be numeric.", call. = FALSE)
  if (!is.numeric(sigma) || length(sigma) != 1L || is.na(sigma) || sigma <= 0) {
    stop("'sigma' must be a single positive number.", call. = FALSE)
  }
  p <- .validate_prob(p)
  if (length(p) != 1L) stop("'p' must be a scalar.", call. = FALSE)
  fm <- .match_family(family)
  if (is.null(nu)) nu <- .default_nu(fm$name)
  if (!is.numeric(nu) || length(nu) != 1L || is.na(nu) || nu <= 0) {
    stop("'nu' must be a single positive number.", call. = FALSE)
  }
  .Call(C_qrmixed_pzgh, as.double(q), as.double(mu), as.double(sigma),
        p, fm$code, as.double(nu), isTRUE(lower.tail), isTRUE(log.p))
}

#' Quantile Function of the Zero-Quantile Generalized Hyperbolic Distribution
#'
#' Computes the inverse cumulative distribution function \eqn{F^{-1}(u)} of a
#' Z-GH distribution. Uses exact closed-form expressions for \code{"ald"} and
#' symmetric \code{"zghst"} (\code{p = 0.5}), and adaptive bracketing with
#' \code{\link[stats]{uniroot}} for all remaining Z-GH subfamilies.
#'
#' @param prob Numeric vector of probabilities.
#' @param mu Numeric vector of locations (recycled as needed).
#' @param sigma Positive numeric scale parameter.
#' @param p Skewness (quantile) parameter in \code{(0, 1)}.
#' @param family Character string naming the Z-GH subfamily.
#' @param nu Positive shape parameter (ignored for \code{"ald"}).
#' @param lower.tail Logical; if \code{TRUE}, probabilities are \eqn{P(X \le x)}.
#' @param log.p Logical; if \code{TRUE}, probabilities \code{prob} are given as
#'   \eqn{\log(prob)}.
#' @return Numeric vector of quantiles.
#' @export
qzgh <- function(prob, mu = 0, sigma = 1, p = 0.5, family = "zvg",
                 nu = NULL, lower.tail = TRUE, log.p = FALSE) {
  if (!is.numeric(prob)) stop("'prob' must be numeric.", call. = FALSE)
  if (!is.numeric(mu)) stop("'mu' must be numeric.", call. = FALSE)
  if (!is.numeric(sigma) || length(sigma) != 1L || is.na(sigma) || sigma <= 0) {
    stop("'sigma' must be a single positive number.", call. = FALSE)
  }
  p <- .validate_prob(p)
  if (length(p) != 1L) stop("'p' must be a scalar.", call. = FALSE)
  fm <- .match_family(family)
  if (is.null(nu)) nu <- .default_nu(fm$name)
  if (!is.numeric(nu) || length(nu) != 1L || is.na(nu) || nu <= 0) {
    stop("'nu' must be a single positive number.", call. = FALSE)
  }
  if (length(prob) == 0L || length(mu) == 0L) return(numeric(0L))

  if (isTRUE(log.p)) {
    u <- if (isTRUE(lower.tail)) exp(as.double(prob)) else -expm1(as.double(prob))
  } else {
    u <- if (isTRUE(lower.tail)) as.double(prob) else 1.0 - as.double(prob)
  }

  z_std <- numeric(length(u))
  bad_u <- !is.na(u) & (u < 0.0 | u > 1.0)
  if (any(bad_u)) {
    warning("NaNs produced", call. = FALSE)
    z_std[bad_u] <- NaN
  }

  no_root <- FALSE
  for (i in seq_along(u)) {
    ui <- u[i]
    if (is.na(ui)) {
      if (!bad_u[i]) z_std[i] <- ui
      next
    }
    if (bad_u[i]) next
    if (ui == 0.0) {
      z_std[i] <- -Inf
    } else if (ui == 1.0) {
      z_std[i] <- Inf
    } else if (abs(ui - p) < 1e-14) {
      z_std[i] <- 0.0
    } else if (fm$name == "ald") {
      z_std[i] <- if (ui <= p) {
        sqrt(p / (2.0 * (1.0 - p))) * log(ui / p)
      } else {
        -sqrt((1.0 - p) / (2.0 * p)) * log((1.0 - ui) / (1.0 - p))
      }
    } else if (fm$name == "zghst" && abs(p - 0.5) < 1e-14) {
      z_std[i] <- stats::qt(ui, df = nu)
    } else {
      ut <- min(max(ui, 1e-13), 1.0 - 1e-13)
      fn <- function(z) {
        pzgh(z, mu = 0.0, sigma = 1.0, p = p, family = fm$name, nu = nu) - ut
      }
      # Double the bracket away from zero; heavy tails can need very large values
      sgn <- if (ut < p) -1.0 else 1.0
      far <- sgn
      while (sgn * fn(far) < 0.0 && abs(far) < 1e60) far <- 2.0 * far
      if (sgn * fn(far) < 0.0) {
        z_std[i] <- NaN
        no_root <- TRUE
      } else {
        near <- if (abs(far) > 1.0) 0.5 * far else 0.0
        z_std[i] <- stats::uniroot(fn, lower = min(near, far),
                                   upper = max(near, far), tol = 1e-10)$root
      }
    }
  }

  if (no_root) {
    warning("NaNs produced: some quantiles lie too far in the tail to be computed",
            call. = FALSE)
  }
  n_out <- max(length(z_std), length(mu))
  rep_len(as.double(mu), n_out) + sigma * rep_len(z_std, n_out)
}

#' Random Generation from the Z-GH Distribution
#'
#' @param n Non-negative integer number of draws.
#' @param mu Numeric vector of locations.
#' @param sigma Positive numeric scale parameter.
#' @param p Skewness (quantile) parameter in \code{(0, 1)}.
#' @param family Character string naming the Z-GH subfamily.
#' @param nu Positive shape parameter (ignored for \code{"ald"}).
#' @return Numeric vector of length \code{n}.
#' @export
rzgh <- function(n, mu = 0, sigma = 1, p = 0.5, family = "zvg", nu = NULL) {
  n <- as.integer(n)
  if (length(n) != 1L || is.na(n) || n < 0L) {
    stop("'n' must be a non-negative integer.", call. = FALSE)
  }
  if (!is.numeric(mu)) stop("'mu' must be numeric.", call. = FALSE)
  if (!is.numeric(sigma) || length(sigma) != 1L || is.na(sigma) || sigma <= 0) {
    stop("'sigma' must be a single positive number.", call. = FALSE)
  }
  p <- .validate_prob(p)
  if (length(p) != 1L) stop("'p' must be a scalar.", call. = FALSE)
  fm <- .match_family(family)
  if (is.null(nu)) nu <- .default_nu(fm$name)
  if (!is.numeric(nu) || length(nu) != 1L || is.na(nu) || nu <= 0) {
    stop("'nu' must be a single positive number.", call. = FALSE)
  }
  .Call(C_qrmixed_rzgh, n, as.double(mu), as.double(sigma),
        p, fm$code, as.double(nu))
}

#' Implicit Robustness Weights for Z-GH Distributions
#'
#' Computes \eqn{\omega(z) = E[W^{-1} \mid z]} for standardized residuals
#' \eqn{z = (y - \mu)/\sigma}.
#'
#' @param z Numeric vector of standardized residuals.
#' @param p Skewness (quantile) parameter in \code{(0, 1)}.
#' @param family Character string naming the Z-GH subfamily.
#' @param nu Positive shape parameter (ignored for \code{"ald"}).
#' @return Numeric vector of implicit robustness weights.
#' @export
zgh_weights <- function(z, p = 0.5, family = "zvg", nu = NULL) {
  if (!is.numeric(z)) stop("'z' must be numeric.", call. = FALSE)
  p <- .validate_prob(p)
  if (length(p) != 1L) stop("'p' must be a scalar.", call. = FALSE)
  fm <- .match_family(family)
  if (is.null(nu)) nu <- .default_nu(fm$name)
  if (!is.numeric(nu) || length(nu) != 1L || is.na(nu) || nu <= 0) {
    stop("'nu' must be a single positive number.", call. = FALSE)
  }
  .Call(C_qrmixed_weights, as.double(z), p, fm$code, as.double(nu))
}

#' Exact Random Generation from the Generalized Inverse Gaussian Distribution
#'
#' Draws independent variates from \eqn{\mathrm{GIG}(\lambda, \chi, \psi)}
#' with density proportional to \eqn{u^{\lambda - 1} \exp\{-(\chi/u + \psi u)/2\}}
#' using the pure C99 Hormann and Leydold (2014) algorithm.
#'
#' @param n Non-negative integer number of draws.
#' @param lambda Numeric index parameter (recycled).
#' @param chi Non-negative numeric parameter (recycled).
#' @param psi Non-negative numeric parameter (recycled).
#' @return Numeric vector of length \code{n}.
#' @export
rgig <- function(n, lambda, chi, psi) {
  n <- as.integer(n)
  if (length(n) != 1L || is.na(n) || n < 0L) {
    stop("'n' must be a non-negative integer.", call. = FALSE)
  }
  if (!is.numeric(lambda) || !is.numeric(chi) || !is.numeric(psi)) {
    stop("'lambda', 'chi', and 'psi' must be numeric.", call. = FALSE)
  }
  if (anyNA(lambda) || anyNA(chi) || anyNA(psi)) {
    stop("'lambda', 'chi', and 'psi' must not contain NA.", call. = FALSE)
  }
  if (any(chi < 0) || any(psi < 0)) {
    stop("'chi' and 'psi' must be non-negative.", call. = FALSE)
  }
  .Call(C_qrmixed_rgig, n, as.double(lambda), as.double(chi), as.double(psi))
}
