# Exported S3 generic and methods for Nonlinear Mixed-Effects Quantile Regression

#' Fit a Z-GH Nonlinear Mixed-Effects Quantile Regression Model
#'
#' Fits a parametric quantile regression nonlinear mixed-effects model under the
#' zero-quantile generalized hyperbolic (Z-GH) family using a Gauss-Newton
#' preconditioned SAEM algorithm implemented in pure C99 with an RPN bytecode
#' virtual machine (zero R callbacks during estimation).
#'
#' @param y Response vector or two-sided nonlinear formula.
#' @param ... Additional arguments passed to methods.
#' @return An object of class \code{"qrMixed"} (if \code{length(p) == 1}) or
#'   \code{"qrMixed_list"} (if \code{length(p) > 1}).
#' @export
qr_nlmm <- function(y, ...) {
  UseMethod("qr_nlmm")
}

.fit_single_nlmm <- function(y_ord, x_ord, cov_ord, nc, gi, bc, jbeta_bc, jb_bc,
                             k, q, p, fm, cs, nu_init, estimate.nu, nu_grid,
                             init_beta, init_sigma, init_Psi, ctrl, gn.steps,
                             lm.damping, beta_names, z_names, call_obj,
                             expr_chr, nl_meta = NULL) {
  N <- length(y_ord)
  n <- gi$n
  t0 <- proc.time()[["elapsed"]]
  raw <- .Call(C_qrmixed_saem_nlmm,
               y_ord, x_ord, cov_ord, as.integer(nc),
               gi$starts, gi$ni,
               bc, jbeta_bc, jb_bc,
               as.integer(k), as.integer(q),
               as.double(p), fm$code, cs$code,
               as.double(nu_init), isTRUE(estimate.nu), as.double(nu_grid),
               as.double(init_beta), as.double(init_sigma), init_Psi,
               ctrl$max.iter, ctrl$m, ctrl$c, as.integer(gn.steps),
               as.double(lm.damping), ctrl$tol, ctrl$M.IS)
  elapsed <- proc.time()[["elapsed"]] - t0

  beta <- as.numeric(raw$beta)
  names(beta) <- beta_names
  Psi <- matrix(as.numeric(raw$Psi), nrow = q, ncol = q,
                dimnames = list(z_names, z_names))
  alpha <- .pack_cov_alpha(Psi, cs$name)
  n_alpha <- length(alpha)
  est_nu_flag <- isTRUE(estimate.nu) && fm$name != "ald"

  score_i <- raw$score_i
  Ie <- crossprod(score_i)
  vcov_mat <- .safe_inv_info(Ie)
  theta_names <- c(beta_names, "sigma", names(alpha), if (est_nu_flag) "nu")
  dimnames(vcov_mat) <- list(theta_names, theta_names)
  se_all <- sqrt(pmax(diag(vcov_mat), 0.0))
  names(se_all) <- theta_names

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

  # Conditional fitted values via C99 VM
  fitted_ord <- numeric(N)
  for (i in seq_len(n)) {
    s0 <- gi$starts[i]
    m_i <- gi$ni[i]
    idx <- (s0 + 1L):(s0 + m_i)
    covi <- if (nc > 0L) as.double(cov_ord[idx, , drop = FALSE]) else numeric(0L)
    fitted_ord[idx] <- .Call(C_qrmixed_eval_bc,
                             x_ord[idx], beta, as.double(ranef_mat[i, ]),
                             covi, as.integer(nc),
                             bc$ops, bc$args, bc$consts)
  }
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
  colnames(hist_obj$beta) <- beta_names
  colnames(hist_obj$alpha) <- names(alpha)
  cm <- .compute_conv_metrics(hist_obj, se_all, est_nu_flag)

  out <- list(
    call = call_obj,
    model_type = "NLMM",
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
    x = x_ord[gi$inv_order],
    covar = if (nc > 0L) cov_ord[gi$inv_order, , drop = FALSE] else NULL,
    groups = gi$groups_ord[gi$inv_order],
    n = n,
    N = N,
    n.iter = n_it,
    max.iter = ctrl$max.iter,
    tol = ctrl$tol,
    max.rel.change = cm$max.rel.change,
    max.se.change = cm$max.se.change,
    converged = isTRUE(raw$converged),
    accept.rate = as.numeric(raw$accept_rate),
    elapsed = elapsed,
    c = ctrl$c,
    K1 = as.integer(floor(ctrl$c * ctrl$max.iter)),
    history = hist_obj,
    bc = bc,
    nc = nc,
    exprNL = expr_chr,
    nl_meta = nl_meta
  )
  class(out) <- "qrMixed"
  out
}

#' @rdname qr_nlmm
#' @param x Primary numeric predictor vector of length \code{N}.
#' @param groups Grouping factor/vector of length \code{N}.
#' @param initial Numeric vector of starting values for fixed effects \code{fixed[1..k]}.
#' @param exprNL An \code{expression} or single character string using \code{x},
#'   \code{fixed[j]}, \code{random[r]}, and optionally \code{covar[l]}.
#' @param q Positive integer number of random effects (inferred from \code{exprNL}
#'   if \code{NULL}).
#' @param covar Optional numeric matrix of additional covariates referenced as
#'   \code{covar[l]}.
#' @param p Numeric scalar or vector of skewness (quantile) parameters in \code{(0, 1)}.
#' @param family Z-GH subfamily.
#' @param covariance Random-effects covariance structure.
#' @param nu Optional starting (or fixed) positive shape parameter.
#' @param estimate.nu Logical; estimate \code{nu} via spline-grid SA?
#' @param nu.grid Optional numeric vector of positive grid points for \code{nu}.
#'   The estimate is restricted to its range; see \code{nu.boundary}.
#' @param max.iter Maximum SAEM iterations (default \code{2000}); fits usually stop earlier, when \code{tol} is met.
#' @param m Number of MH draws per subject per iteration (default \code{15}).
#' @param c Fraction of \code{max.iter} used as Phase-1 iterations without memory (default \code{0.2}).
#' @param gn.steps Number of Gauss-Newton proposal iterations (default \code{2}).
#' @param lm.damping Levenberg-Marquardt damping for fixed-effect update (default \code{1e-6}).
#' @param tol Relative convergence tolerance checked in Phase 2 (default \code{2e-4}).
#' @param M.IS Number of multivariate Student-\eqn{t_5} IS draws (default \code{2000}).
#' @param verbose Logical; print progress bar for multi-quantile fits?
#' @export
qr_nlmm.default <- function(y, x, groups, initial, exprNL, q = NULL,
                            covar = NULL, p = 0.5, family = "zvg",
                            covariance = "pdSymm", nu = NULL,
                            estimate.nu = TRUE, nu.grid = NULL,
                            max.iter = 2000L, m = 15L, c = 0.2,
                            gn.steps = 2L, lm.damping = 1e-6,
                            tol = 2e-4, M.IS = 2000L, verbose = TRUE, ...) {
  .check_dots(...)
  call_obj <- match.call()
  call_obj[[1L]] <- quote(qr_nlmm)
  if (!is.numeric(y) || anyNA(y)) stop("'y' must be numeric without NA.", call. = FALSE)
  if (!is.numeric(x) || anyNA(x)) stop("'x' must be numeric without NA.", call. = FALSE)
  N <- length(y)
  if (length(x) != N || length(groups) != N) {
    stop("'y', 'x', and 'groups' must have the same length.", call. = FALSE)
  }
  if (!is.numeric(initial) || length(initial) < 1L || anyNA(initial)) {
    stop("'initial' must be a non-empty numeric vector without NA.", call. = FALSE)
  }
  k <- length(initial)

  expr_chr <- if (is.expression(exprNL)) {
    paste(deparse(exprNL[[1L]], width.cutoff = 500L), collapse = " ")
  } else if (is.character(exprNL) && length(exprNL) == 1L) {
    exprNL
  } else {
    stop("'exprNL' must be an expression or single character string.", call. = FALSE)
  }

  if (is.null(q)) {
    hits <- gregexpr("random\\[\\s*([0-9]+)\\s*\\]", expr_chr, perl = TRUE)
    m_txt <- regmatches(expr_chr, hits)[[1L]]
    if (length(m_txt) == 0L) {
      stop("Could not infer 'q' from 'exprNL'; please supply 'q'.", call. = FALSE)
    }
    q <- max(as.integer(gsub("[^0-9]", "", m_txt)))
  } else {
    q <- as.integer(q)
  }

  nc <- 0L
  cov_mat <- matrix(0.0, nrow = 0L, ncol = 0L)
  if (!is.null(covar)) {
    cov_mat <- as.matrix(covar)
    if (!is.numeric(cov_mat) || nrow(cov_mat) != N || anyNA(cov_mat)) {
      stop("'covar' must be a numeric matrix with N rows and no NA.", call. = FALSE)
    }
    storage.mode(cov_mat) <- "double"
    nc <- ncol(cov_mat)
  }

  bc <- .compile_expr_bytecode(expr_chr, k = k, q = q, nc = nc)
  jbeta_bc <- .compile_jacobian_bytecode(expr_chr, k = k, q = q, nc = nc, target = "fixed")
  jb_bc <- .compile_jacobian_bytecode(expr_chr, k = k, q = q, nc = nc, target = "random")
  if (is.null(bc) || is.null(jbeta_bc) || is.null(jb_bc)) {
    stop("Failed to compile 'exprNL' and its symbolic Jacobians to RPN bytecode.",
         call. = FALSE)
  }

  p_vec <- .validate_prob(p)
  fm <- .match_family(family)
  cs <- .match_cov(covariance)
  gi <- .order_by_group(groups)
  ctrl <- .validate_controls(max.iter, m, c, tol, M.IS, gi$n)

  est_nu_flag <- isTRUE(estimate.nu) && fm$name != "ald"
  nu_init <- if (is.null(nu)) .default_nu(fm$name) else as.double(nu)
  nu_grid <- if (est_nu_flag) {
    if (is.null(nu.grid)) .default_nu_grid(fm$name, G = 15L) else sort(as.double(nu.grid))
  } else {
    nu_init
  }

  y_ord <- as.double(y[gi$order])
  x_ord <- as.double(x[gi$order])
  cov_ord <- if (nc > 0L) cov_mat[gi$order, , drop = FALSE] else numeric(0L)

  beta_names <- names(initial)
  if (is.null(beta_names)) beta_names <- paste0("beta", seq_len(k))
  z_names <- paste0("b", seq_len(q))

  # Compute initial residuals at b = 0
  pred0 <- .Call(C_qrmixed_eval_bc, x_ord, as.double(initial), rep(0.0, q),
                 if (nc > 0L) as.double(cov_ord) else numeric(0L),
                 as.integer(nc), bc$ops, bc$args, bc$consts)
  res0 <- y_ord - pred0
  init_Psi <- diag(.init_psi_nlmm(res0, x_ord, as.double(initial), cov_ord, nc,
                                  q, jb_bc), q)

  if (length(p_vec) == 1L) {
    init_sig <- .default_init_sigma(res0, fm$name, p_vec[1L])
    return(.fit_single_nlmm(y_ord, x_ord, cov_ord, nc, gi, bc, jbeta_bc, jb_bc,
                            k, q, p_vec[1L], fm, cs, nu_init, est_nu_flag,
                            nu_grid, as.double(initial), init_sig, init_Psi,
                            ctrl, gn.steps, lm.damping, beta_names, z_names,
                            call_obj, expr_chr))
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
    out[[idx]] <- .fit_single_nlmm(y_ord, x_ord, cov_ord, nc, gi, bc, jbeta_bc, jb_bc,
                                   k, q, pv, fm, cs, nu_init, est_nu_flag,
                                   nu_grid, as.double(initial), init_sig, init_Psi,
                                   ctrl, gn.steps, lm.damping, beta_names, z_names,
                                   call_obj, expr_chr)
    if (show_pb) utils::setTxtProgressBar(pb, idx)
  }
  attr(out, "p") <- p_vec
  attr(out, "family") <- fm$name
  attr(out, "covariance") <- cs$name
  attr(out, "model_type") <- "NLMM"
  attr(out, "call") <- call_obj
  class(out) <- "qrMixed_list"
  out
}

#' @rdname qr_nlmm
#' @param data Data frame containing the response, predictor, and grouping variables.
#' @param x_var Optional character name of the primary predictor column in \code{data}
#'   (default \code{"x"}).
#' @export
qr_nlmm.formula <- function(y, data, groups, initial, q = NULL, covar = NULL,
                            p = 0.5, family = "zvg", covariance = "pdSymm",
                            nu = NULL, estimate.nu = TRUE, nu.grid = NULL,
                            max.iter = 2000L, m = 15L, c = 0.2,
                            gn.steps = 2L, lm.damping = 1e-6,
                            tol = 2e-4, M.IS = 2000L, verbose = TRUE,
                            x_var = "x", ...) {
  .check_dots(...)
  call_obj <- match.call()
  call_obj[[1L]] <- quote(qr_nlmm)
  if (!inherits(y, "formula") || length(y) != 3L) {
    stop("Formula must be two-sided: response ~ exprNL.", call. = FALSE)
  }
  y_vec <- eval(y[[2L]], envir = data, enclos = environment(y))
  rhs_chr <- paste(deparse(y[[3L]], width.cutoff = 500L), collapse = " ")
  if (!(x_var %in% names(data))) {
    stop(sprintf("Column '%s' not found in 'data'; specify 'x_var'.", x_var),
         call. = FALSE)
  }
  x_vec <- data[[x_var]]
  grp <- if (is.character(groups) && length(groups) == 1L && groups %in% names(data)) {
    data[[groups]]
  } else {
    groups
  }
  N0 <- length(y_vec)
  if (length(x_vec) != N0 || length(grp) != N0) {
    stop("'y', 'x_var', and 'groups' must have compatible lengths.", call. = FALSE)
  }
  keep <- !is.na(y_vec) & !is.na(x_vec) & !is.na(grp)
  cov_sub <- covar
  if (!is.null(covar)) {
    cov_mat0 <- as.matrix(covar)
    if (nrow(cov_mat0) != N0) {
      stop("'covar' must have nrow equal to length of response.", call. = FALSE)
    }
    keep <- keep & stats::complete.cases(cov_mat0)
  }
  if (!any(keep)) {
    stop("No complete observations remain after removing missing values.",
         call. = FALSE)
  }
  na_act <- NULL
  if (!all(keep)) {
    omit_idx <- which(!keep)
    if (!is.null(rownames(data)) && length(rownames(data)) == N0) {
      names(omit_idx) <- rownames(data)[omit_idx]
    }
    class(omit_idx) <- "omit"
    na_act <- omit_idx
    y_vec <- y_vec[keep]
    x_vec <- x_vec[keep]
    grp <- grp[keep]
    if (!is.null(covar)) cov_sub <- as.matrix(covar)[keep, , drop = FALSE]
  }
  fit <- qr_nlmm.default(y = y_vec, x = x_vec, groups = grp,
                         initial = initial, exprNL = rhs_chr, q = q,
                         covar = cov_sub, p = p, family = family,
                         covariance = covariance, nu = nu,
                         estimate.nu = estimate.nu, nu.grid = nu.grid,
                         max.iter = max.iter, m = m, c = c,
                         gn.steps = gn.steps, lm.damping = lm.damping,
                         tol = tol, M.IS = M.IS, verbose = verbose)
  grp_name <- if (is.character(groups) && length(groups) == 1L) groups else NULL
  nl_meta <- list(formula = y, x_var = x_var, group_name = grp_name)
  if (inherits(fit, "qrMixed")) {
    fit$call <- call_obj
    fit$nl_meta <- nl_meta
    if (!is.null(na_act)) fit$na.action <- na_act
  } else {
    for (idx in seq_along(fit)) {
      fit[[idx]]$call <- call_obj
      fit[[idx]]$nl_meta <- nl_meta
      if (!is.null(na_act)) fit[[idx]]$na.action <- na_act
    }
    attr(fit, "call") <- call_obj
    if (!is.null(na_act)) attr(fit, "na.action") <- na_act
  }
  fit
}

# Starting variances of the random effects: the robust variance of the initial
# residuals, on the scale of the response, divided by the mean squared derivative of
# the model with respect to each random effect (at the initial values and b = 0).
# Each effect alone could then explain the initial dispersion, and rescaling an
# effect inside 'exprNL' does not change the fit. Values 10 times smaller can leave
# the algorithm below the maximum; the sample variance can be inflated by outliers.
.init_psi_nlmm <- function(res0, x, initial, covar, nc, q, jb_bc) {
  v0 <- .robust_var(res0)
  covar <- if (nc > 0L) as.double(covar) else numeric(0L)
  slice <- function(v, starts, r) v[seq_len(starts[r + 1L] - starts[r]) + starts[r]]
  d2 <- vapply(seq_len(q), function(r) {
    d <- .Call(C_qrmixed_eval_bc, x, initial, rep(0.0, q), covar, as.integer(nc),
               slice(jb_bc$ops, jb_bc$op_starts, r),
               slice(jb_bc$args, jb_bc$op_starts, r),
               slice(jb_bc$consts, jb_bc$const_starts, r))
    mean(d^2)
  }, numeric(1L))
  d2[!is.finite(d2) | d2 <= 0] <- 1
  v0 / d2
}
