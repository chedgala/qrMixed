# Centralized validation, family/covariance encoding, and shared helpers

.qrmixed_families <- c("ald", "zvg", "zghst", "znig", "zhd", "zgh_half")
.qrmixed_covs     <- c("pdSymm", "pdDiag", "pdIdent", "pdCompSymm")

.match_family <- function(family) {
  if (!is.character(family) || length(family) != 1L || is.na(family)) {
    stop("'family' must be a single character string.", call. = FALSE)
  }
  fam <- match.arg(tolower(family), .qrmixed_families)
  idx <- match(fam, .qrmixed_families) - 1L
  list(name = fam, code = as.integer(idx))
}

.match_cov <- function(covariance) {
  if (!is.character(covariance) || length(covariance) != 1L || is.na(covariance)) {
    stop("'covariance' must be a single character string.", call. = FALSE)
  }
  cs <- match.arg(covariance, .qrmixed_covs)
  idx <- match(cs, .qrmixed_covs) - 1L
  list(name = cs, code = as.integer(idx))
}

.default_nu <- function(fam_name) {
  switch(fam_name,
         ald = 1.0,
         zvg = 2.5,
         zghst = 5.0,
         1.5)
}

# Widened default shape grids so interior MLEs are captured cleanly on
# heavy-tailed and near-Gaussian datasets alike, while respecting regularity
# floors (Z-VG nu >= 1.0 avoids the non-C^1, unbounded-score regime of
# Proposition 2(b) on (0.5, 1); Z-GHST nu >= 1.5).
.default_nu_grid <- function(fam_name, G = 15L) {
  if (fam_name == "ald") return(1.0)
  if (fam_name == "zvg") return(exp(seq(log(1.0), log(40.0), length.out = G)))
  if (fam_name == "zghst") return(exp(seq(log(1.5), log(60.0), length.out = G)))
  exp(seq(log(0.05), log(40.0), length.out = G))
}

# Is the shape estimate at an end of the search grid? If so it is a
# grid-constrained value, and its Wald standard error is not valid.
.nu_boundary <- function(nu, nu_grid, est_nu_flag) {
  if (!isTRUE(est_nu_flag) || length(nu_grid) < 2L) return("none")
  if (nu <= min(nu_grid) * (1 + 1e-6)) return("lower")
  if (nu >= max(nu_grid) * (1 - 1e-6)) return("upper")
  "none"
}

.cov_n_params <- function(q, cov_name) {
  switch(cov_name,
         pdSymm     = as.integer(q * (q + 1L) / 2L),
         pdDiag     = as.integer(q),
         pdIdent    = 1L,
         pdCompSymm = if (q == 1L) 1L else 2L)
}

.pack_cov_alpha <- function(Psi, cov_name) {
  q <- nrow(Psi)
  if (cov_name == "pdSymm") {
    # Row-wise lower triangle, matching qr_pack_cov_alpha() and
    # qr_cov_deriv_trace_quad() in C (scores, standard errors, and history).
    vals <- numeric(q * (q + 1L) / 2L)
    nms <- character(length(vals))
    idx <- 1L
    for (j in seq_len(q)) {
      for (l in seq_len(j)) {
        vals[idx] <- Psi[j, l]
        nms[idx] <- paste0("Psi[", j, ",", l, "]")
        idx <- idx + 1L
      }
    }
    names(vals) <- nms
    return(vals)
  }
  if (cov_name == "pdDiag") {
    vals <- diag(Psi)
    names(vals) <- paste0("Psi[", seq_len(q), ",", seq_len(q), "]")
    return(vals)
  }
  if (cov_name == "pdIdent") {
    return(c("Psi.diag" = mean(diag(Psi))))
  }
  if (cov_name == "pdCompSymm") {
    if (q == 1L) return(c("Psi.diag" = Psi[1L, 1L]))
    return(c("Psi.diag" = Psi[1L, 1L], "Psi.off" = Psi[1L, 2L]))
  }
  numeric(0L)
}

.safe_inv_info <- function(Ie) {
  Ie <- 0.5 * (Ie + t(Ie))
  # Invert on the unit-diagonal scale: the parameters can have very different
  # curvatures (e.g. a nearly singular Psi), which must not affect the others.
  d <- sqrt(diag(Ie))
  d[!is.finite(d) | d <= 0] <- 1.0
  dd <- outer(d, d)
  R <- Ie / dd
  if (!all(is.finite(R))) return(matrix(NA_real_, nrow(Ie), ncol(Ie)))
  inv <- tryCatch(solve(R), error = function(e) NULL)
  if (is.null(inv) || !all(is.finite(inv))) {
    eg <- eigen(R, symmetric = TRUE)
    tol <- max(eg$values) * 1e-10
    inv_vals <- ifelse(eg$values > tol, 1.0 / eg$values, 0.0)
    inv <- eg$vectors %*% (inv_vals * t(eg$vectors))
  }
  inv <- inv / dd
  0.5 * (inv + t(inv))
}

.validate_prob <- function(p) {
  if (!is.numeric(p) || length(p) < 1L || anyNA(p) || any(!is.finite(p)) ||
      any(p <= 0) || any(p >= 1)) {
    stop("'p' must contain finite values strictly in (0, 1).", call. = FALSE)
  }
  as.double(p)
}

.validate_controls <- function(max.iter, m, c, tol, M.IS, n) {
  max.iter <- as.integer(max.iter)
  m <- as.integer(m)
  M.IS <- as.integer(M.IS)
  c <- as.double(c)
  tol <- as.double(tol)
  if (length(max.iter) != 1L || is.na(max.iter) || max.iter < 10L) {
    stop("'max.iter' must be an integer >= 10.", call. = FALSE)
  }
  if (length(m) != 1L || is.na(m) || m < 1L) {
    stop("'m' must be a positive integer.", call. = FALSE)
  }
  if (length(c) != 1L || is.na(c) || c <= 0 || c >= 1) {
    stop("'c' must be a single numeric value strictly in (0, 1).", call. = FALSE)
  }
  if (length(tol) != 1L || is.na(tol) || tol <= 0) {
    stop("'tol' must be a positive numeric scalar.", call. = FALSE)
  }
  if (length(M.IS) != 1L || is.na(M.IS) || M.IS < 50L) {
    stop("'M.IS' must be an integer >= 50.", call. = FALSE)
  }
  list(max.iter = max.iter, m = m, c = c, tol = tol, M.IS = M.IS)
}

.order_by_group <- function(groups) {
  if (anyNA(groups)) stop("'groups' must not contain NA values.", call. = FALSE)
  g_fac <- factor(groups)
  ord <- order(g_fac)
  g_ord <- g_fac[ord]
  rl <- rle(as.integer(g_ord))
  ni <- as.integer(rl$lengths)
  starts <- as.integer(c(0L, cumsum(ni[-length(ni)])))
  list(
    order = ord,
    inv_order = order(ord),
    levels = levels(g_fac),
    groups_ord = g_ord,
    starts = starts,
    ni = ni,
    n = length(ni)
  )
}

.default_init_sigma <- function(res0, fam_name, p) {
  mad_s <- stats::median(abs(res0)) / 0.67448975
  if (!is.finite(mad_s) || mad_s <= 0) mad_s <- stats::sd(res0)
  if (!is.finite(mad_s) || mad_s <= 0) mad_s <- 1.0
  if (fam_name == "ald") {
    return(max(mean(abs(res0)) * sqrt(2.0 / max(p * (1.0 - p), 0.05)) * 0.5, 1e-3))
  }
  max(mad_s * 0.7, 1e-3)
}

.parse_random_formula <- function(random) {
  if (!inherits(random, "formula") || length(random) != 2L) {
    stop("'random' must be a one-sided formula of the form ~ terms | group.",
         call. = FALSE)
  }
  rhs <- random[[2L]]
  if (!is.call(rhs) || !identical(rhs[[1L]], as.name("|"))) {
    stop("'random' must include a grouping bar '|', e.g., ~ 1 + time | id.",
         call. = FALSE)
  }
  z_form <- as.formula(call("~", rhs[[2L]]), env = environment(random))
  g_expr <- rhs[[3L]]
  list(z_formula = z_form, group_expr = g_expr, group_name = deparse(g_expr))
}

.check_dots <- function(...) {
  dots <- eval(substitute(alist(...)))
  if (length(dots) > 0L) {
    nms <- names(dots)
    if (is.null(nms)) {
      bad <- paste0("<unnamed#", seq_along(dots), ">")
    } else {
      bad <- ifelse(nzchar(nms), nms, paste0("<unnamed#", seq_along(dots), ">"))
    }
    stop(sprintf("Unused or unrecognized argument(s): %s",
                 paste(bad, collapse = ", ")), call. = FALSE)
  }
  invisible(NULL)
}

.compute_conv_metrics <- function(history, se_all, est_nu_flag) {
  n_it <- nrow(history$beta)
  if (is.null(n_it) || n_it < 2L) {
    return(list(max.rel.change = NA_real_, max.se.change = NA_real_))
  }
  b_cur <- as.numeric(history$beta[n_it, ])
  b_prev <- as.numeric(history$beta[n_it - 1L, ])
  s_cur <- as.numeric(history$sigma[n_it])
  s_prev <- as.numeric(history$sigma[n_it - 1L])
  a_cur <- if (!is.null(history$alpha) && ncol(history$alpha) > 0L) {
    as.numeric(history$alpha[n_it, ])
  } else {
    numeric(0L)
  }
  a_prev <- if (!is.null(history$alpha) && ncol(history$alpha) > 0L) {
    as.numeric(history$alpha[n_it - 1L, ])
  } else {
    numeric(0L)
  }
  cur_vec <- c(b_cur, s_cur, a_cur,
               if (isTRUE(est_nu_flag)) as.numeric(history$nu[n_it]))
  prev_vec <- c(b_prev, s_prev, a_prev,
                if (isTRUE(est_nu_flag)) as.numeric(history$nu[n_it - 1L]))
  delta <- abs(cur_vec - prev_vec)
  max_rel <- max(delta / (abs(prev_vec) + 1e-3))
  max_se <- if (length(se_all) == length(delta) && any(se_all > 0)) {
    max(delta / pmax(as.numeric(se_all), 1e-8))
  } else {
    NA_real_
  }
  list(max.rel.change = max_rel, max.se.change = max_se)
}

.resolve_level <- function(level) {
  if (is.numeric(level) && length(level) == 1L && !is.na(level)) {
    if (level == 0) return("population")
    if (level == 1) return("subject")
  }
  if (is.character(level) && length(level) >= 1L && !is.na(level[1L])) {
    return(match.arg(level[1L], c("subject", "population")))
  }
  stop("'level' must be 'subject' (or 1) or 'population' (or 0).", call. = FALSE)
}

.zgh_prior_params <- function(fam_name, nu) {
  switch(fam_name,
         ald      = list(lam = 1.0,       chi = 0.0, psi = 2.0),
         zvg      = list(lam = nu,        chi = 0.0, psi = 2.0 * nu),
         zghst    = list(lam = -0.5 * nu, chi = nu,  psi = 0.0),
         znig     = list(lam = -0.5,      chi = nu,  psi = nu),
         zhd      = list(lam = -1.0,      chi = nu,  psi = nu),
         zgh_half = list(lam = 0.5,       chi = nu,  psi = nu),
         list(lam = 1.0, chi = 0.0, psi = 2.0))
}

.get_ranef_cov <- function(object) {
  if (!is.null(object$ranef.cov) && length(dim(object$ranef.cov)) == 3L) {
    return(object$ranef.cov)
  }
  n <- object$n
  q <- ncol(object$ranef)
  ids <- rownames(object$ranef)
  effs <- colnames(object$ranef)
  arr <- array(0.0, dim = c(q, q, n), dimnames = list(effs, effs, ids))
  if (object$model_type == "LMM" && !is.null(object$Z) && !is.null(object$weights)) {
    Psi_inv <- .safe_inv_info(object$Psi)
    sig2 <- max(object$sigma^2, 1e-12)
    grp_chr <- as.character(object$groups)
    for (i in seq_len(n)) {
      idx <- which(grp_chr == ids[i])
      Zi <- object$Z[idx, , drop = FALSE]
      wi <- object$weights[idx]
      prec_i <- Psi_inv + crossprod(Zi, wi * Zi) / sig2
      arr[, , i] <- .safe_inv_info(prec_i)
    }
  } else {
    for (i in seq_len(n)) arr[, , i] <- object$Psi
  }
  arr
}

# Variance of the initial residuals, for the starting value of Psi. The smaller of
# the sample variance and the squared MAD is used, because a few extreme residuals
# can inflate the former by orders of magnitude.
.robust_var <- function(r) {
  v <- stats::var(r)
  m <- stats::mad(r)^2
  max(if (m > 0) min(v, m) else v, 1e-12)
}
