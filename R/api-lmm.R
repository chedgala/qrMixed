# Exported S3 generic and methods for Linear Mixed-Effects Quantile Regression

#' Fit a Z-GH Linear Mixed-Effects Quantile Regression Model
#'
#' Fits a parametric quantile regression linear mixed-effects model under the
#' zero-quantile generalized hyperbolic (Z-GH) family using an exact block Gibbs
#' SAEM algorithm implemented in pure C99.
#'
#' @param y Response vector or fixed-effects model formula.
#' @param ... Additional arguments passed to methods.
#' @return An object of class \code{"qrMixed"} (if \code{length(p) == 1}) or
#'   \code{"qrMixed_list"} (if \code{length(p) > 1}).
#' @export
qr_lmm <- function(y, ...) {
  UseMethod("qr_lmm")
}

.fit_single_lmm <- function(y_ord, X_ord, Z_ord, gi, p, fm, cs, nu_init,
                            estimate.nu, nu_grid, init_beta, init_sigma,
                            init_Psi, ctrl, n_chains, x_names, z_names,
                            call_obj, formula_meta = NULL) {
  k <- ncol(X_ord)
  q <- ncol(Z_ord)
  N <- length(y_ord)
  n <- gi$n

  t0 <- proc.time()[["elapsed"]]
  raw <- .Call(C_qrmixed_saem_lmm,
               y_ord, X_ord, Z_ord,
               gi$starts, gi$ni,
               as.double(p), fm$code, cs$code,
               as.double(nu_init), isTRUE(estimate.nu), as.double(nu_grid),
               as.double(init_beta), as.double(init_sigma), init_Psi,
               ctrl$max.iter, ctrl$m, ctrl$c, as.integer(n_chains),
               ctrl$tol, ctrl$M.IS)
  elapsed <- proc.time()[["elapsed"]] - t0

  beta <- as.numeric(raw$beta)
  names(beta) <- x_names
  Psi <- matrix(as.numeric(raw$Psi), nrow = q, ncol = q,
                dimnames = list(z_names, z_names))
  alpha <- .pack_cov_alpha(Psi, cs$name)
  n_alpha <- length(alpha)
  est_nu_flag <- isTRUE(estimate.nu) && fm$name != "ald"

  score_i <- raw$score_i
  Ie <- crossprod(score_i)
  vcov_mat <- .safe_inv_info(Ie)
  theta_names <- c(x_names, "sigma", names(alpha), if (est_nu_flag) "nu")
  dimnames(vcov_mat) <- list(theta_names, theta_names)
  se_all <- sqrt(pmax(diag(vcov_mat), 0.0))
  names(se_all) <- theta_names

  # Map subject-ordered quantities back to original observation order
  ranef_mat <- matrix(as.numeric(raw$ranef), nrow = n, ncol = q,
                      dimnames = list(gi$levels, z_names))
  rcov_arr <- aperm(array(as.numeric(raw$ranef_cov), dim = c(n, q, q)),
                    c(2L, 3L, 1L))
  dimnames(rcov_arr) <- list(z_names, z_names, gi$levels)
  w_ord <- as.numeric(raw$weights)
  weights <- w_ord[gi$inv_order]
  subj_w <- vapply(seq_len(n), function(i) {
    idx <- (gi$starts[i] + 1L):(gi$starts[i] + gi$ni[i])
    mean(w_ord[idx])
  }, numeric(1L))
  names(subj_w) <- gi$levels

  Psi_inv <- .safe_inv_info(Psi)
  mahal <- rowSums((ranef_mat %*% Psi_inv) * ranef_mat)
  names(mahal) <- gi$levels

  grp_idx <- rep(seq_len(n), times = gi$ni)
  fitted_ord <- as.numeric(X_ord %*% beta) + rowSums(Z_ord * ranef_mat[grp_idx, , drop = FALSE])
  fitted_vals <- fitted_ord[gi$inv_order]
  y_orig <- y_ord[gi$inv_order]
  res_raw <- y_orig - fitted_vals

  npar <- as.integer(k + 1L + n_alpha + if (est_nu_flag) 1L else 0L)
  ll <- as.numeric(raw$loglik)
  aic <- -2.0 * ll + 2.0 * npar
  bic <- -2.0 * ll + log(N) * npar
  n_it <- as.integer(raw$n_iter)
  hist_obj <- list(
    beta = raw$hist_beta[seq_len(n_it), , drop = FALSE],
    sigma = raw$hist_sigma[seq_len(n_it)],
    nu = raw$hist_nu[seq_len(n_it)],
    alpha = raw$hist_alpha[seq_len(n_it), , drop = FALSE],
    K1 = as.integer(floor(ctrl$c * ctrl$max.iter))
  )
  colnames(hist_obj$beta) <- x_names
  colnames(hist_obj$alpha) <- names(alpha)
  cm <- .compute_conv_metrics(hist_obj, se_all, est_nu_flag)

  out <- list(
    call = call_obj,
    model_type = "LMM",
    family = fm$name,
    covariance = cs$name,
    p = p,
    beta = beta,
    sigma = as.numeric(raw$sigma),
    Psi = Psi,
    alpha = alpha,
    nu = as.numeric(raw$nu),
    estimate.nu = est_nu_flag,
    loglik = ll,
    aic = aic,
    bic = bic,
    npar = npar,
    se.beta = se_all[seq_len(k)],
    se.sigma = as.numeric(se_all[k + 1L]),
    se.alpha = se_all[(k + 2L):(k + 1L + n_alpha)],
    se.nu = if (est_nu_flag) as.numeric(se_all[npar]) else 0.0,
    nu.grid = if (est_nu_flag) nu_grid else NULL,
    nu.boundary = .nu_boundary(as.numeric(raw$nu), nu_grid, est_nu_flag),
    se = se_all,
    vcov = vcov_mat,
    ranef = ranef_mat,
    ranef.cov = rcov_arr,
    weights = weights,
    subject.weights = subj_w,
    mahalanobis = mahal,
    fitted.values = fitted_vals,
    residuals = res_raw,
    y = y_orig,
    X = X_ord[gi$inv_order, , drop = FALSE],
    Z = Z_ord[gi$inv_order, , drop = FALSE],
    groups = gi$groups_ord[gi$inv_order],
    n = n,
    N = N,
    n.iter = n_it,
    max.iter = ctrl$max.iter,
    tol = ctrl$tol,
    max.rel.change = cm$max.rel.change,
    max.se.change = cm$max.se.change,
    converged = isTRUE(raw$converged),
    accept.rate = 1.0,
    elapsed = elapsed,
    c = ctrl$c,
    K1 = as.integer(floor(ctrl$c * ctrl$max.iter)),
    history = hist_obj,
    formula_meta = formula_meta
  )
  class(out) <- "qrMixed"
  out
}

#' @rdname qr_lmm
#' @param x Fixed-effects design matrix (\code{N x k}).
#' @param z Random-effects design matrix (\code{N x q}).
#' @param groups Grouping factor/vector of length \code{N}.
#' @param p Numeric scalar or vector of skewness (quantile) parameters in \code{(0, 1)}.
#' @param family Z-GH subfamily: \code{"ald"}, \code{"zvg"}, \code{"zghst"},
#'   \code{"znig"}, \code{"zhd"}, or \code{"zgh_half"}.
#' @param covariance Random-effects covariance structure: \code{"pdSymm"},
#'   \code{"pdDiag"}, \code{"pdIdent"}, or \code{"pdCompSymm"}.
#' @param nu Optional starting (or fixed) positive shape parameter.
#' @param estimate.nu Logical; estimate shape parameter \code{nu} via spline-grid SA?
#' @param nu.grid Optional numeric vector of positive grid points for \code{nu}.
#'   The estimate is restricted to its range; see \code{nu.boundary}.
#' @param max.iter Maximum SAEM iterations (default \code{2000}); fits usually stop earlier, when \code{tol} is met.
#' @param m Number of Gibbs draws per chain per iteration (default \code{15}).
#' @param c Fraction of \code{max.iter} used as Phase-1 iterations without memory (default \code{0.2}).
#' @param n.chains Number of parallel persistent chains; default chooses
#'   \code{max(1, min(5, ceiling(50 / n)))}.
#' @param tol Relative convergence tolerance checked in Phase 2 (default \code{1e-4}).
#' @param M.IS Number of multivariate Student-\eqn{t_5} importance sampling draws
#'   for the observed log-likelihood (default \code{2000}).
#' @param verbose Logical; print progress bar for multi-quantile fits?
#' @export
qr_lmm.default <- function(y, x, z, groups, p = 0.5, family = "zvg",
                           covariance = "pdSymm", nu = NULL,
                           estimate.nu = TRUE, nu.grid = NULL,
                           max.iter = 2000L, m = 15L, c = 0.2,
                           n.chains = NULL, tol = 1e-4, M.IS = 2000L,
                           verbose = TRUE, ...) {
  .check_dots(...)
  call_obj <- match.call()
  call_obj[[1L]] <- quote(qr_lmm)
  if (!is.numeric(y) || anyNA(y)) stop("'y' must be numeric without NA.", call. = FALSE)
  x <- as.matrix(x)
  z <- as.matrix(z)
  if (!is.numeric(x) || anyNA(x)) stop("'x' must be numeric without NA.", call. = FALSE)
  if (!is.numeric(z) || anyNA(z)) stop("'z' must be numeric without NA.", call. = FALSE)
  N <- length(y)
  if (nrow(x) != N || nrow(z) != N || length(groups) != N) {
    stop("'y', 'x', 'z', and 'groups' must have compatible lengths.", call. = FALSE)
  }

  p_vec <- .validate_prob(p)
  fm <- .match_family(family)
  cs <- .match_cov(covariance)
  gi <- .order_by_group(groups)
  ctrl <- .validate_controls(max.iter, m, c, tol, M.IS, gi$n)
  if (is.null(n.chains)) {
    n_chains <- max(1L, min(5L, as.integer(ceiling(50 / gi$n))))
  } else {
    n_chains <- max(1L, as.integer(n.chains))
  }

  est_nu_flag <- isTRUE(estimate.nu) && fm$name != "ald"
  nu_init <- if (is.null(nu)) .default_nu(fm$name) else as.double(nu)
  if (!is.numeric(nu_init) || length(nu_init) != 1L || is.na(nu_init) || nu_init <= 0) {
    stop("'nu' must be a single positive number.", call. = FALSE)
  }
  nu_grid <- if (est_nu_flag) {
    if (is.null(nu.grid)) .default_nu_grid(fm$name, G = 15L) else sort(as.double(nu.grid))
  } else {
    nu_init
  }

  y_ord <- as.double(y[gi$order])
  X_ord <- x[gi$order, , drop = FALSE]
  Z_ord <- z[gi$order, , drop = FALSE]
  storage.mode(X_ord) <- "double"
  storage.mode(Z_ord) <- "double"

  x_names <- colnames(x)
  if (is.null(x_names)) x_names <- paste0("x", seq_len(ncol(x)))
  z_names <- colnames(z)
  if (is.null(z_names)) z_names <- paste0("z", seq_len(ncol(z)))

  # OLS starting values
  ols <- tryCatch(qr.coef(qr(X_ord), y_ord), error = function(e) rep(0.0, ncol(X_ord)))
  ols[!is.finite(ols)] <- 0.0
  res0 <- y_ord - as.numeric(X_ord %*% ols)
  # Starting variances on the scale of the response, divided by the mean square of
  # each column of z, so that the units of the covariates do not change the fit.
  z2 <- colMeans(Z_ord^2)
  z2[!is.finite(z2) | z2 <= 0] <- 1
  init_Psi <- diag(0.25 * .robust_var(res0) / z2, ncol(Z_ord))

  if (length(p_vec) == 1L) {
    init_sig <- .default_init_sigma(res0, fm$name, p_vec[1L])
    return(.fit_single_lmm(y_ord, X_ord, Z_ord, gi, p_vec[1L], fm, cs, nu_init,
                           est_nu_flag, nu_grid, ols, init_sig, init_Psi,
                           ctrl, n_chains, x_names, z_names, call_obj))
  }

  out <- vector("list", length(p_vec))
  names(out) <- sprintf("p=%.2f", p_vec)
  show_pb <- isTRUE(verbose) && length(p_vec) > 1L
  if (show_pb) {
    pb <- utils::txtProgressBar(min = 0L, max = length(p_vec), style = 3L)
    on.exit(close(pb), add = TRUE)
  }
  for (idx in seq_along(p_vec)) {
    pv <- p_vec[idx]
    init_sig <- .default_init_sigma(res0, fm$name, pv)
    out[[idx]] <- .fit_single_lmm(y_ord, X_ord, Z_ord, gi, pv, fm, cs, nu_init,
                                  est_nu_flag, nu_grid, ols, init_sig, init_Psi,
                                  ctrl, n_chains, x_names, z_names, call_obj)
    if (show_pb) utils::setTxtProgressBar(pb, idx)
  }
  attr(out, "p") <- p_vec
  attr(out, "family") <- fm$name
  attr(out, "covariance") <- cs$name
  attr(out, "model_type") <- "LMM"
  attr(out, "call") <- call_obj
  class(out) <- "qrMixed_list"
  out
}

#' @rdname qr_lmm
#' @param random One-sided random-effects formula of the form \code{~ terms | group}.
#' @param data Data frame containing variables referenced in the formulas.
#' @export
qr_lmm.formula <- function(y, random, data, p = 0.5, family = "zvg",
                           covariance = "pdSymm", nu = NULL,
                           estimate.nu = TRUE, nu.grid = NULL,
                           max.iter = 2000L, m = 15L, c = 0.2,
                           n.chains = NULL, tol = 1e-4, M.IS = 2000L,
                           verbose = TRUE, ...) {
  .check_dots(...)
  call_obj <- match.call()
  call_obj[[1L]] <- quote(qr_lmm)
  fixed_form <- y
  rf <- .parse_random_formula(random)
  mf_x0 <- stats::model.frame(fixed_form, data = data, na.action = stats::na.pass)
  mf_z0 <- stats::model.frame(rf$z_formula, data = data, na.action = stats::na.pass)
  grp0 <- eval(rf$group_expr, envir = data, enclos = environment(random))
  if (length(grp0) != nrow(data)) {
    stop("Grouping variable in 'random' must have length equal to nrow(data).",
         call. = FALSE)
  }
  keep <- stats::complete.cases(mf_x0) & !is.na(grp0)
  if (ncol(mf_z0) > 0L) {
    keep <- keep & stats::complete.cases(mf_z0)
  }
  if (!any(keep)) {
    stop("No complete observations remain after removing missing values.",
         call. = FALSE)
  }
  na_act <- NULL
  if (!all(keep)) {
    omit_idx <- which(!keep)
    names(omit_idx) <- rownames(data)[omit_idx]
    class(omit_idx) <- "omit"
    na_act <- omit_idx
    data_sub <- data[keep, , drop = FALSE]
  } else {
    data_sub <- data
  }
  mf_fixed <- stats::model.frame(fixed_form, data = data_sub, na.action = stats::na.fail)
  y_vec <- as.double(stats::model.response(mf_fixed))
  tr_x <- stats::terms(mf_fixed)
  xlev_x <- stats::.getXlevels(tr_x, mf_fixed)
  X_mat <- stats::model.matrix(tr_x, mf_fixed)

  mf_z <- stats::model.frame(rf$z_formula, data = data_sub, na.action = stats::na.fail)
  tr_z <- stats::terms(mf_z)
  xlev_z <- stats::.getXlevels(tr_z, mf_z)
  Z_mat <- stats::model.matrix(tr_z, mf_z)
  grp <- eval(rf$group_expr, envir = data_sub, enclos = environment(random))

  fit <- qr_lmm.default(y = y_vec, x = X_mat, z = Z_mat, groups = grp, p = p,
                        family = family, covariance = covariance, nu = nu,
                        estimate.nu = estimate.nu, nu.grid = nu.grid,
                        max.iter = max.iter, m = m, c = c, n.chains = n.chains,
                        tol = tol, M.IS = M.IS, verbose = verbose)
  meta <- list(
    fixed_formula = fixed_form,
    random_formula = rf$z_formula,
    group_name = rf$group_name,
    terms_x = tr_x,
    xlev_x = xlev_x,
    terms_z = tr_z,
    xlev_z = xlev_z
  )
  if (inherits(fit, "qrMixed")) {
    fit$call <- call_obj
    fit$formula_meta <- meta
    if (!is.null(na_act)) fit$na.action <- na_act
  } else {
    for (idx in seq_along(fit)) {
      fit[[idx]]$call <- call_obj
      fit[[idx]]$formula_meta <- meta
      if (!is.null(na_act)) fit[[idx]]$na.action <- na_act
    }
    attr(fit, "call") <- call_obj
    if (!is.null(na_act)) attr(fit, "na.action") <- na_act
  }
  fit
}
