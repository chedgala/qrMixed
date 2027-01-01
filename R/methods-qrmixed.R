# Complete S3 modeling methods and diagnostics for qrMixed & qrMixed_list

#' Extract Random Effects
#'
#' @param object A fitted model object.
#' @param condVar Logical; attach subject-specific conditional covariance
#'   matrices as \code{attr(., "postVar")} (array of dimension
#'   \code{q x q x n})? Default \code{FALSE}.
#' @param augFrame Logical; return a data frame augmenting predicted random
#'   effects with subject-invariant covariates? Default \code{FALSE}.
#' @param data Optional original data frame used to locate subject-invariant
#'   covariates when \code{augFrame = TRUE}.
#' @param ... Additional arguments passed to methods.
#' @return A matrix (or data frame when \code{augFrame = TRUE}) of
#'   conditional mean random effects.
#' @export
ranef <- function(object, ...) {
  UseMethod("ranef")
}

#' @export
ranef.qrMixed <- function(object, condVar = FALSE, augFrame = FALSE,
                          data = NULL, ...) {
  re <- object$ranef
  if (isTRUE(augFrame)) {
    df_out <- as.data.frame(re)
    ids <- rownames(re)
    grp_chr <- as.character(object$groups)
    src <- if (!is.null(data) && is.data.frame(data) && nrow(data) == object$N) {
      data
    } else if (object$model_type == "LMM" && !is.null(object$X)) {
      as.data.frame(object$X[, colnames(object$X) != "(Intercept)", drop = FALSE])
    } else if (!is.null(object$covar)) {
      as.data.frame(object$covar)
    } else {
      NULL
    }
    if (!is.null(src) && ncol(src) > 0L) {
      first_idx <- match(ids, grp_chr)
      for (cn in colnames(src)) {
        if (cn %in% colnames(df_out)) next
        col_v <- src[[cn]]
        spl <- split(col_v, grp_chr)
        is_inv <- all(vapply(spl, function(v) length(unique(v)) <= 1L, logical(1L)))
        if (is_inv) {
          df_out[[cn]] <- col_v[first_idx]
        }
      }
    }
    re <- df_out
  }
  if (isTRUE(condVar)) {
    attr(re, "postVar") <- .get_ranef_cov(object)
  }
  re
}

#' Extract Fixed Effects
#'
#' @param object A fitted model object.
#' @param ... Additional arguments passed to methods.
#' @return A named numeric vector (or matrix for \code{"qrMixed_list"}) of
#'   fixed-effect estimates.
#' @export
fixef <- function(object, ...) {
  UseMethod("fixef")
}

#' @export
fixef.qrMixed <- function(object, ...) {
  object$beta
}

#' @export
fixef.qrMixed_list <- function(object, ...) {
  coef.qrMixed_list(object, ...)
}

#' @export
getCall.qrMixed_list <- function(x, ...) {
  attr(x, "call")
}

.update_qrmixed <- function(object, formula., extras, evaluate = TRUE,
                            envir = parent.frame()) {
  call <- stats::getCall(object)
  if (is.null(call)) {
    stop("Need an object with call component.", call. = FALSE)
  }
  if (!is.null(formula.)) {
    old_f <- stats::formula(object)
    if (is.null(old_f)) {
      stop("Cannot update formula for a model fitted without a formula interface.",
           call. = FALSE)
    }
    call$y <- stats::update.formula(old_f, formula.)
  }
  if (length(extras) > 0L) {
    existing <- !is.na(match(names(extras), names(call)))
    for (a in names(extras)[existing]) call[[a]] <- extras[[a]]
    if (any(!existing)) {
      call <- c(as.list(call), extras[!existing])
      call <- as.call(call)
    }
  }
  if (isTRUE(evaluate)) eval(call, envir) else call
}

#' @export
update.qrMixed <- function(object, formula., ..., evaluate = TRUE) {
  extras <- match.call(expand.dots = FALSE)$...
  f_upd <- if (missing(formula.)) NULL else formula.
  .update_qrmixed(object, f_upd, extras, evaluate = evaluate,
                  envir = parent.frame())
}

#' @export
update.qrMixed_list <- function(object, formula., ..., evaluate = TRUE) {
  extras <- match.call(expand.dots = FALSE)$...
  f_upd <- if (missing(formula.)) NULL else formula.
  .update_qrmixed(object, f_upd, extras, evaluate = evaluate,
                  envir = parent.frame())
}

#' @export
formula.qrMixed <- function(x, type = c("fixed", "random"), ...) {
  type <- match.arg(type)
  if (!is.null(x$formula_meta)) {
    return(if (type == "fixed") x$formula_meta$fixed_formula else x$formula_meta$random_formula)
  }
  if (!is.null(x$nl_meta$formula)) {
    return(if (type == "fixed") x$nl_meta$formula else NULL)
  }
  NULL
}

#' @export
formula.qrMixed_list <- function(x, type = c("fixed", "random"), ...) {
  formula.qrMixed(x[[1L]], type = type, ...)
}

#' @export
terms.qrMixed <- function(x, type = c("fixed", "random"), ...) {
  type <- match.arg(type)
  if (!is.null(x$formula_meta)) {
    return(if (type == "fixed") x$formula_meta$terms_x else x$formula_meta$terms_z)
  }
  if (!is.null(x$nl_meta$formula) && type == "fixed") {
    return(stats::terms(x$nl_meta$formula))
  }
  stop("Model 'terms' are only available for objects fitted via the formula interface.",
       call. = FALSE)
}

#' @export
simulate.qrMixed <- function(object, nsim = 1, seed = NULL, ...) {
  if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    stats::runif(1)
  }
  if (is.null(seed)) {
    RNGstate <- get(".Random.seed", envir = .GlobalEnv)
  } else {
    R.seed <- get(".Random.seed", envir = .GlobalEnv)
    set.seed(seed)
    RNGstate <- structure(seed, kind = as.list(RNGkind()))
    on.exit(assign(".Random.seed", R.seed, envir = .GlobalEnv))
  }
  nsim <- as.integer(nsim)
  if (length(nsim) != 1L || is.na(nsim) || nsim < 1L) {
    stop("'nsim' must be a positive integer.", call. = FALSE)
  }
  n <- object$n
  N <- object$N
  q <- ncol(object$Psi)
  Psi_sym <- 0.5 * (object$Psi + t(object$Psi))
  eg <- eigen(Psi_sym, symmetric = TRUE)
  Psi_half <- eg$vectors %*% (sqrt(pmax(eg$values, 0.0)) * t(eg$vectors))

  grp_chr <- as.character(object$groups)
  re_idx <- match(grp_chr, rownames(object$ranef))
  if (object$model_type == "LMM") {
    xb <- as.numeric(object$X %*% object$beta)
  } else {
    subj_idx_list <- lapply(seq_len(n), function(i) which(re_idx == i))
  }

  val <- matrix(NA_real_, nrow = N, ncol = nsim)
  for (s in seq_len(nsim)) {
    z_b <- matrix(stats::rnorm(n * q), nrow = n, ncol = q)
    b_mat <- z_b %*% Psi_half
    eps <- rzgh(N, mu = 0, sigma = object$sigma, p = object$p,
                family = object$family, nu = object$nu)
    if (object$model_type == "LMM") {
      mu_s <- xb + rowSums(object$Z * b_mat[re_idx, , drop = FALSE])
    } else {
      mu_s <- numeric(N)
      for (i in seq_len(n)) {
        idx <- subj_idx_list[[i]]
        if (length(idx) == 0L) next
        covi <- if (object$nc > 0L) {
          as.double(object$covar[idx, , drop = FALSE])
        } else {
          numeric(0L)
        }
        mu_s[idx] <- .Call(C_qrmixed_eval_bc,
                           object$x[idx], object$beta, as.double(b_mat[i, ]),
                           covi, as.integer(object$nc),
                           object$bc$ops, object$bc$args, object$bc$consts)
      }
    }
    val[, s] <- mu_s + eps
  }
  val <- as.data.frame(val)
  colnames(val) <- paste0("sim_", seq_len(nsim))
  attr(val, "seed") <- RNGstate
  val
}

#' Simulated Envelope for Randomized Quantile Residuals
#'
#' @param object A fitted \code{qrMixed} object.
#' @param ... Additional arguments passed to methods.
#' @return A data frame containing theoretical normal quantiles, sorted
#'   randomized quantile residuals, and simulated envelope bounds.
#' @export
envelope <- function(object, ...) {
  UseMethod("envelope")
}

#' @rdname envelope
#' @param B Integer number of Monte Carlo envelope replicates (default \code{100}).
#' @param level Nominal pointwise envelope coverage (default \code{0.95}).
#' @export
envelope.qrMixed <- function(object, B = 100L, level = 0.95, ...) {
  r_obs <- sort(residuals.qrMixed(object, type = "quantile"))
  N <- length(r_obs)
  theo <- stats::qnorm(stats::ppoints(N))
  sims <- matrix(stats::rnorm(as.integer(B) * N), nrow = as.integer(B), ncol = N)
  sims <- t(apply(sims, 1L, sort))
  alpha_lo <- 0.5 * (1.0 - level)
  alpha_hi <- 1.0 - alpha_lo
  data.frame(
    theoretical = theo,
    observed = r_obs,
    lower = apply(sims, 2L, stats::quantile, probs = alpha_lo, names = FALSE),
    upper = apply(sims, 2L, stats::quantile, probs = alpha_hi, names = FALSE),
    median = apply(sims, 2L, stats::median)
  )
}

#' @export
print.qrMixed <- function(x, digits = 4L, ...) {
  cat(sprintf("Z-GH Quantile %s (%s, %s) at p = %.3f\n",
              x$model_type, toupper(x$family), x$covariance, x$p))
  max_it_val <- if (!is.null(x$max.iter)) x$max.iter else x$n.iter
  conv_txt <- if (isTRUE(x$converged)) {
    sprintf("converged in %d / %d iterations", x$n.iter, max_it_val)
  } else if (!is.null(x$max.rel.change) && is.finite(x$max.rel.change)) {
    sprintf("NOT converged by tol = %.1e (reached max.iter = %d; last rel. change = %.2e)",
            x$tol, x$n.iter, x$max.rel.change)
  } else {
    sprintf("NOT converged (reached max.iter = %d)", x$n.iter)
  }
  cat(sprintf("Subjects = %d; Observations = %d\nConvergence: %s\n",
              x$n, x$N, conv_txt))
  cat("\nFixed effects:\n")
  print(round(x$beta, digits))
  cat(sprintf("\nscale (sigma) = %s", format(round(x$sigma, digits))))
  if (x$estimate.nu) {
    cat(sprintf("   shape (nu) = %s", format(round(x$nu, digits))))
  }
  cat(sprintf("\nlogLik = %.2f   AIC = %.2f   BIC = %.2f   time = %.2fs\n",
              x$loglik, x$aic, x$bic, x$elapsed))
  invisible(x)
}

#' @export
summary.qrMixed <- function(object, ...) {
  k <- length(object$beta)
  zval <- object$beta / object$se.beta
  pval <- 2.0 * stats::pnorm(-abs(zval))
  coef_tab <- cbind(
    Estimate = object$beta,
    "Std. Error" = object$se.beta,
    "CI 2.5%" = object$beta - 1.959964 * object$se.beta,
    "CI 97.5%" = object$beta + 1.959964 * object$se.beta,
    "z value" = zval,
    "Pr(>|z|)" = pval
  )
  res <- list(
    model_type = object$model_type,
    family = object$family,
    covariance = object$covariance,
    p = object$p,
    n = object$n,
    N = object$N,
    coef = coef_tab,
    sigma = object$sigma,
    se.sigma = object$se.sigma,
    nu = object$nu,
    se.nu = object$se.nu,
    estimate.nu = object$estimate.nu,
    nu.boundary = object$nu.boundary,
    Psi = object$Psi,
    loglik = object$loglik,
    aic = object$aic,
    bic = object$bic,
    npar = object$npar,
    n.iter = object$n.iter,
    max.iter = object$max.iter,
    tol = object$tol,
    max.rel.change = object$max.rel.change,
    max.se.change = object$max.se.change,
    converged = object$converged,
    accept.rate = object$accept.rate,
    elapsed = object$elapsed,
    ranef = object$ranef
  )
  class(res) <- "summary.qrMixed"
  res
}

#' @export
print.summary.qrMixed <- function(x, digits = 4L, ...) {
  cat("---------------------------------------------------\n")
  cat(sprintf("Z-GH Quantile %s | family = %s | cov = %s\n",
              x$model_type, toupper(x$family), x$covariance))
  cat("---------------------------------------------------\n")
  cat(sprintf("Quantile p = %.3f | Subjects = %d | Observations = %d\n\n",
              x$p, x$n, x$N))
  cat("Fixed effects:\n")
  stats::printCoefmat(x$coef, digits = digits, P.values = TRUE, has.Pvalue = TRUE)
  cat(sprintf("\nScale: sigma = %.4f (SE = %.4f)\n", x$sigma, x$se.sigma))
  if (x$estimate.nu) {
    cat(sprintf("Shape: nu    = %.4f (SE = %.4f)\n", x$nu, x$se.nu))
    if (isTRUE(x$nu.boundary %in% c("lower", "upper"))) {
      cat(sprintf(paste0("  Note: nu is at the %s end of its search grid; ",
                         "its SE is not valid.\n        Consider a wider 'nu.grid'.\n"),
                  x$nu.boundary))
    }
  }
  cat("\nRandom-effects covariance Psi:\n")
  print(round(x$Psi, digits))
  cat("\nRandom effects (first 6 subjects):\n")
  print(round(utils::head(x$ranef, 6L), digits))
  if (nrow(x$ranef) > 6L) {
    cat(sprintf("... (%d more subjects; use ranef() for all)\n", nrow(x$ranef) - 6L))
  }
  cat(sprintf("\nlogLik = %.2f | AIC = %.2f | BIC = %.2f | npar = %d\n",
              x$loglik, x$aic, x$bic, x$npar))
  max_it_val <- if (!is.null(x$max.iter)) x$max.iter else x$n.iter
  cat(sprintf("Iterations = %d / %d | Accept = %.3f | Time = %.2fs\n",
              x$n.iter, max_it_val, x$accept.rate, x$elapsed))
  if (isTRUE(x$converged)) {
    if (!is.null(x$max.rel.change) && is.finite(x$max.rel.change)) {
      cat(sprintf("Convergence: TRUE (max rel. change = %.2e < tol = %.1e)\n",
                  x$max.rel.change, x$tol))
    } else {
      cat("Convergence: TRUE\n")
    }
  } else if (!is.null(x$max.rel.change) && is.finite(x$max.rel.change)) {
    cat(sprintf("Convergence: FALSE (reached max.iter = %d; max rel. change = %.2e vs tol = %.1e; max |step|/SE = %.2e)\n",
                x$n.iter, x$max.rel.change, x$tol, x$max.se.change))
  } else {
    cat("Convergence: FALSE (reached max.iter)\n")
  }
  invisible(x)
}

#' @export
coef.qrMixed <- function(object, level = 0, ...) {
  lv <- .resolve_level(level)
  if (lv == "population") return(object$beta)

  n <- object$n
  k <- length(object$beta)
  mat <- matrix(rep(object$beta, each = n), nrow = n, ncol = k,
                dimnames = list(rownames(object$ranef), names(object$beta)))
  re <- object$ranef
  re_nms <- colnames(re)
  b_nms <- colnames(mat)
  extra_cols <- NULL

  if (object$model_type == "LMM") {
    m_cols <- intersect(re_nms, b_nms)
    for (cn in m_cols) mat[, cn] <- mat[, cn] + re[, cn]
    u_cols <- setdiff(re_nms, b_nms)
    if (length(m_cols) == 0L && ncol(re) <= ncol(mat) &&
        all(grepl("^z[0-9]+$", re_nms))) {
      for (j in seq_len(ncol(re))) mat[, j] <- mat[, j] + re[, j]
    } else if (length(u_cols) > 0L) {
      extra_cols <- re[, u_cols, drop = FALSE]
    }
  } else {
    n_add <- min(ncol(re), ncol(mat))
    for (j in seq_len(n_add)) mat[, j] <- mat[, j] + re[, j]
    if (ncol(re) > ncol(mat)) {
      extra_cols <- re[, (ncol(mat) + 1L):ncol(re), drop = FALSE]
    }
  }
  df_out <- as.data.frame(mat)
  if (!is.null(extra_cols)) df_out <- cbind(df_out, as.data.frame(extra_cols))
  df_out
}

#' @export
vcov.qrMixed <- function(object, ...) {
  object$vcov
}

#' @export
fitted.qrMixed <- function(object, level = "subject", ...) {
  lv <- .resolve_level(level)
  if (lv == "subject") return(object$fitted.values)
  predict.qrMixed(object, level = "population")
}

#' @export
residuals.qrMixed <- function(object, type = c("raw", "quantile", "pearson"),
                              level = "subject", ...) {
  type <- match.arg(type)
  lv <- .resolve_level(level)
  mu_hat <- fitted.qrMixed(object, level = lv)
  if (type == "raw") {
    return(if (lv == "subject") object$residuals else (object$y - mu_hat))
  }
  if (type == "pearson") {
    return((object$y - mu_hat) / object$sigma)
  }
  u <- pzgh(object$y, mu = mu_hat, sigma = object$sigma,
            p = object$p, family = object$family, nu = object$nu)
  u <- pmin(pmax(u, 1e-12), 1.0 - 1e-12)
  stats::qnorm(u)
}

#' @export
predict.qrMixed <- function(object, newdata = NULL, level = "subject", ...) {
  level <- .resolve_level(level)
  if (is.null(newdata)) {
    if (level == "subject") return(object$fitted.values)
    if (object$model_type == "LMM") return(as.numeric(object$X %*% object$beta))
    return(as.numeric(.Call(C_qrmixed_eval_bc,
                            object$x, object$beta, rep(0.0, ncol(object$ranef)),
                            if (object$nc > 0L) as.double(object$covar) else numeric(0L),
                            as.integer(object$nc),
                            object$bc$ops, object$bc$args, object$bc$consts)))
  }
  if (object$model_type == "LMM") {
    if (is.null(object$formula_meta)) {
      stop("Provide 'qr_lmm' fit via formula interface for 'newdata' prediction.",
           call. = FALSE)
    }
    meta <- object$formula_meta
    tt <- stats::delete.response(meta$terms_x)
    mf <- stats::model.frame(tt, data = newdata, xlev = meta$xlev_x)
    X_new <- stats::model.matrix(tt, mf)
    pred <- as.numeric(X_new %*% object$beta)
    if (level == "subject" && meta$group_name %in% names(newdata)) {
      mf_z <- stats::model.frame(meta$terms_z, data = newdata, xlev = meta$xlev_z)
      Z_new <- stats::model.matrix(meta$terms_z, mf_z)
      g_new <- as.character(newdata[[meta$group_name]])
      re_idx <- match(g_new, rownames(object$ranef))
      known <- !is.na(re_idx)
      if (any(known)) {
        pred[known] <- pred[known] + rowSums(
          Z_new[known, , drop = FALSE] * object$ranef[re_idx[known], , drop = FALSE]
        )
      }
    }
    return(pred)
  }
  # NLMM prediction (population or subject-specific for known group IDs)
  x_col <- if (!is.null(object$nl_meta$x_var) && object$nl_meta$x_var %in% names(newdata)) {
    object$nl_meta$x_var
  } else {
    "x"
  }
  if (!(x_col %in% names(newdata))) {
    stop(sprintf("Column '%s' not found in 'newdata'.", x_col), call. = FALSE)
  }
  x_new <- as.double(newdata[[x_col]])
  cov_mat_new <- if (object$nc > 0L) {
    as.matrix(newdata[, colnames(object$covar), drop = FALSE])
  } else {
    NULL
  }
  cov_new <- if (object$nc > 0L) as.double(cov_mat_new) else numeric(0L)
  pred <- as.numeric(.Call(C_qrmixed_eval_bc, x_new, object$beta,
                           rep(0.0, ncol(object$ranef)),
                           cov_new, as.integer(object$nc),
                           object$bc$ops, object$bc$args, object$bc$consts))
  if (level == "subject") {
    g_cand <- c(object$nl_meta$group_name, "groups", "id")
    g_cand <- g_cand[!is.na(g_cand) & nzchar(g_cand)]
    g_col <- g_cand[g_cand %in% names(newdata)]
    if (length(g_col) > 0L) {
      g_new <- as.character(newdata[[g_col[1L]]])
      known_ids <- intersect(unique(g_new), rownames(object$ranef))
      for (sid in known_ids) {
        idx <- which(g_new == sid)
        covi <- if (object$nc > 0L) {
          as.double(cov_mat_new[idx, , drop = FALSE])
        } else {
          numeric(0L)
        }
        pred[idx] <- as.numeric(.Call(
          C_qrmixed_eval_bc, x_new[idx], object$beta,
          as.double(object$ranef[sid, ]), covi, as.integer(object$nc),
          object$bc$ops, object$bc$args, object$bc$consts
        ))
      }
    }
  }
  pred
}

#' @export
logLik.qrMixed <- function(object, ...) {
  val <- object$loglik
  attr(val, "df") <- object$npar
  attr(val, "nobs") <- object$N
  class(val) <- "logLik"
  val
}

#' @export
nobs.qrMixed <- function(object, ...) {
  object$N
}

#' @export
AIC.qrMixed <- function(object, ..., k = 2) {
  dots <- list(...)
  if (length(dots) == 0L) return(-2.0 * object$loglik + k * object$npar)
  objs <- c(list(object), dots)
  data.frame(
    df = vapply(objs, function(o) o$npar, integer(1L)),
    AIC = vapply(objs, function(o) -2.0 * o$loglik + k * o$npar, numeric(1L))
  )
}

#' @export
BIC.qrMixed <- function(object, ...) {
  AIC.qrMixed(object, ..., k = log(object$N))
}

#' @export
extractAIC.qrMixed <- function(fit, scale, k = 2, ...) {
  c(edf = fit$npar, AIC = -2.0 * fit$loglik + k * fit$npar)
}

#' @export
anova.qrMixed <- function(object, ...) {
  objs <- c(list(object), list(...))
  if (length(objs) < 2L) stop("Supply two or more 'qrMixed' models to compare.", call. = FALSE)
  df <- vapply(objs, function(o) o$npar, integer(1L))
  ll <- vapply(objs, function(o) o$loglik, numeric(1L))
  aic <- vapply(objs, function(o) o$aic, numeric(1L))
  bic <- vapply(objs, function(o) o$bic, numeric(1L))
  lbl <- vapply(objs, function(o) paste0(toupper(o$family), "/", o$covariance), character(1L))
  ord <- order(df)
  df <- df[ord]; ll <- ll[ord]; aic <- aic[ord]; bic <- bic[ord]; lbl <- lbl[ord]
  lrt <- c(NA_real_, pmax(2.0 * diff(ll), 0.0))
  ddf <- c(NA_integer_, diff(df))
  pval <- ifelse(!is.na(lrt) & ddf > 0L, stats::pchisq(lrt, df = pmax(ddf, 1L), lower.tail = FALSE), NA_real_)
  tab <- data.frame(
    Model = lbl, df = df, logLik = round(ll, 2),
    AIC = round(aic, 2), BIC = round(bic, 2),
    LRT = round(lrt, 3), df_diff = ddf, p_value = pval,
    row.names = seq_along(objs)
  )
  tab
}

#' @export
confint.qrMixed <- function(object, parm, level = 0.95, ...) {
  cf <- object$beta
  se <- object$se.beta
  nms <- names(cf)
  if (missing(parm)) {
    idx <- seq_along(cf)
  } else if (is.character(parm)) {
    idx <- match(parm, nms)
  } else {
    idx <- parm
  }
  a <- (1.0 - level) / 2.0
  z_crit <- stats::qnorm(1.0 - a)
  pct <- sprintf("%.1f %%", 100 * c(a, 1.0 - a))
  out <- cbind(cf[idx] - z_crit * se[idx], cf[idx] + z_crit * se[idx])
  rownames(out) <- nms[idx]
  colnames(out) <- pct
  out
}

#' @export
sigma.qrMixed <- function(object, ...) {
  object$sigma
}

#' Extract Random-Effects Variance Components
#'
#' @param x A fitted model object.
#' @param sigma Optional scale factor included for compatibility with
#'   \code{nlme::VarCorr}; ignored by \code{VarCorr.qrMixed}.
#' @param ... Additional arguments passed to methods.
#' @return A list containing the covariance matrix \code{Psi}, standard
#'   deviations \code{sd}, correlation matrix \code{cor}, and structure name.
#' @export
VarCorr <- function(x, sigma = 1, ...) {
  UseMethod("VarCorr")
}

#' @export
VarCorr.qrMixed <- function(x, sigma = 1, ...) {
  Psi <- x$Psi
  sds <- sqrt(pmax(diag(Psi), 0.0))
  # Correlations with a zero-variance effect are undefined (NA)
  cor_mat <- matrix(NA_real_, nrow(Psi), ncol(Psi), dimnames = dimnames(Psi))
  pos <- sds > 0
  if (any(pos)) cor_mat[pos, pos] <- stats::cov2cor(Psi[pos, pos, drop = FALSE])
  diag(cor_mat) <- 1.0
  out <- list(Psi = Psi, sd = sds, cor = cor_mat,
              structure = x$covariance, sigma = x$sigma)
  class(out) <- "VarCorr.qrMixed"
  out
}

#' @export
print.VarCorr.qrMixed <- function(x, digits = 4L, ...) {
  cat(sprintf("Random effects covariance (%s):\n", x$structure))
  vars <- diag(x$Psi)
  sds <- x$sd
  q <- length(sds)
  tab <- data.frame(
    Variance = formatC(vars, format = "f", digits = digits),
    Std.Dev. = formatC(sds, format = "f", digits = digits),
    row.names = names(sds),
    stringsAsFactors = FALSE
  )
  if (q > 1L) {
    cor_chr <- matrix("", nrow = q, ncol = q - 1L)
    colnames(cor_chr) <- names(sds)[seq_len(q - 1L)]
    for (i in 2L:q) {
      for (j in 1L:(i - 1L)) {
        cor_chr[i, j] <- formatC(x$cor[i, j], format = "f", digits = digits)
      }
    }
    colnames(cor_chr)[1L] <- "Corr"
    tab <- cbind(tab, as.data.frame(cor_chr, stringsAsFactors = FALSE))
  }
  print(tab, quote = FALSE)
  if (!is.null(x$sigma) && is.finite(x$sigma)) {
    cat(sprintf("Scale parameter (sigma): %s\n",
                formatC(x$sigma, format = "f", digits = digits)))
  }
  invisible(x)
}

#' Approximate Confidence Intervals for All Model Parameters
#'
#' Computes Wald confidence intervals for fixed effects and variance-covariance
#' parameters, using the log scale for strictly positive scale, shape, and
#' diagonal variance parameters (matching \code{nlme::intervals}).
#'
#' @param object A fitted model object.
#' @param level Nominal confidence level in \code{(0, 1)} (default \code{0.95}).
#' @param ... Additional arguments passed to methods.
#' @return An object of class \code{"intervals.qrMixed"}.
#' @export
intervals <- function(object, level = 0.95, ...) {
  UseMethod("intervals")
}

#' @rdname intervals
#' @param which Subset of parameters: \code{"all"}, \code{"fixed"}, or
#'   \code{"var-cov"}.
#' @export
intervals.qrMixed <- function(object, level = 0.95,
                              which = c("all", "fixed", "var-cov"), ...) {
  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
      level <= 0 || level >= 1) {
    stop("'level' must be a single number strictly in (0, 1).", call. = FALSE)
  }
  which <- match.arg(which)
  z_crit <- stats::qnorm(1.0 - 0.5 * (1.0 - level))

  fixed_mat <- cbind(
    lower = object$beta - z_crit * object$se.beta,
    "est." = object$beta,
    upper = object$beta + z_crit * object$se.beta
  )
  rownames(fixed_mat) <- names(object$beta)

  alpha <- object$alpha
  se_a <- object$se.alpha
  vc_mat <- matrix(NA_real_, nrow = length(alpha), ncol = 3L,
                   dimnames = list(names(alpha), c("lower", "est.", "upper")))
  is_var <- grepl("^Psi\\.diag$|^Psi\\[([0-9]+),\\1\\]$", names(alpha)) & (alpha > 0)
  for (i in seq_along(alpha)) {
    if (is_var[i] && is.finite(se_a[i])) {
      se_l <- se_a[i] / alpha[i]
      vc_mat[i, ] <- c(alpha[i] * exp(-z_crit * se_l),
                       alpha[i],
                       alpha[i] * exp(z_crit * se_l))
    } else {
      vc_mat[i, ] <- c(alpha[i] - z_crit * se_a[i],
                       alpha[i],
                       alpha[i] + z_crit * se_a[i])
    }
  }

  se_ls <- if (is.finite(object$se.sigma)) object$se.sigma / max(object$sigma, 1e-12) else NA_real_
  sig_row <- c(object$sigma * exp(-z_crit * se_ls),
               object$sigma,
               object$sigma * exp(z_crit * se_ls))
  if (isTRUE(object$estimate.nu)) {
    nu_ok <- !isTRUE(object$nu.boundary %in% c("lower", "upper"))
    se_ln <- if (nu_ok && is.finite(object$se.nu)) object$se.nu / max(object$nu, 1e-12) else NA_real_
    nu_row <- c(object$nu * exp(-z_crit * se_ln),
                object$nu,
                object$nu * exp(z_crit * se_ln))
    scale_mat <- rbind(sigma = sig_row, nu = nu_row)
  } else {
    scale_mat <- rbind(sigma = sig_row)
  }
  colnames(scale_mat) <- c("lower", "est.", "upper")

  out <- list(
    level = level,
    model_type = object$model_type,
    family = object$family,
    covariance = object$covariance,
    p = object$p
  )
  if (which != "var-cov") out$fixed <- fixed_mat
  if (which != "fixed") {
    out$var_cov <- vc_mat
    out$scale <- scale_mat
  }
  class(out) <- "intervals.qrMixed"
  out
}

#' @export
print.intervals.qrMixed <- function(x, digits = 4L, ...) {
  cat(sprintf("Approximate %.0f%% confidence intervals (%s, %s, %s, p = %.3f)\n",
              100 * x$level, x$model_type, toupper(x$family), x$covariance, x$p))
  if (!is.null(x$fixed)) {
    cat("\nFixed effects:\n")
    print(round(x$fixed, digits))
  }
  if (!is.null(x$var_cov)) {
    cat(sprintf("\nRandom-effects covariance (%s):\n", x$covariance))
    print(round(x$var_cov, digits))
  }
  if (!is.null(x$scale)) {
    cat("\nScale and shape parameters (log-scale intervals):\n")
    print(round(x$scale, digits))
  }
  invisible(x)
}

#' Check for Singular Random-Effects Covariance Fit
#'
#' @param x A fitted model object.
#' @param tol Numerical tolerance on the standard-deviation scale (default
#'   \code{1e-4}).
#' @return Logical scalar (or vector for \code{"qrMixed_list"}).
#' @export
isSingular <- function(x, tol = 1e-4) {
  UseMethod("isSingular")
}

#' @export
isSingular.qrMixed <- function(x, tol = 1e-4) {
  Psi_s <- 0.5 * (x$Psi + t(x$Psi))
  ev <- eigen(Psi_s, symmetric = TRUE, only.values = TRUE)$values
  sds <- sqrt(pmax(diag(Psi_s), 0.0))
  isTRUE(any(sds < tol) || min(sqrt(pmax(ev, 0.0))) < tol)
}

#' @export
isSingular.qrMixed_list <- function(x, tol = 1e-4) {
  vapply(x, isSingular.qrMixed, logical(1L), tol = tol)
}

#' Extract Number of Grouping Levels (Subjects)
#'
#' @param object A fitted model object.
#' @param ... Additional arguments passed to methods.
#' @return A named integer scalar giving the number of subjects/groups.
#' @export
ngrps <- function(object, ...) {
  UseMethod("ngrps")
}

#' @export
ngrps.qrMixed <- function(object, ...) {
  gnm <- if (!is.null(object$formula_meta$group_name)) {
    object$formula_meta$group_name
  } else if (!is.null(object$nl_meta$group_name)) {
    object$nl_meta$group_name
  } else {
    "groups"
  }
  val <- as.integer(object$n)
  names(val) <- gnm
  val
}

#' @export
ngrps.qrMixed_list <- function(object, ...) {
  ngrps.qrMixed(object[[1L]], ...)
}

#' Extract Random-Effects, Conditional, or Marginal Variance-Covariance Matrix
#'
#' @param obj A fitted model object.
#' @param ... Additional arguments passed to methods.
#' @return A covariance matrix (or named list of matrices when multiple
#'   \code{individuals} are requested).
#' @export
getVarCov <- function(obj, ...) {
  UseMethod("getVarCov")
}

#' @rdname getVarCov
#' @param individuals Integer indices or character IDs of subjects for
#'   \code{type = "marginal"} or \code{"conditional"}.
#' @param type Covariance type: \code{"random.effects"}, \code{"marginal"}, or
#'   \code{"conditional"}.
#' @export
getVarCov.qrMixed <- function(obj, individuals = 1L,
                              type = c("random.effects", "marginal", "conditional"),
                              ...) {
  type <- match.arg(type)
  if (type == "random.effects") {
    out <- obj$Psi
    attr(out, "group.levels") <- rownames(obj$ranef)
    return(out)
  }
  if (obj$model_type != "LMM") {
    stop("type = 'marginal' and 'conditional' are only supported for LMM objects.",
         call. = FALSE)
  }
  pr <- .zgh_prior_params(obj$family, obj$nu)
  vt <- vartheta_p(obj$p, family = obj$family, nu = obj$nu)
  m1 <- .Call(C_qrmixed_gig_moment, pr$lam, pr$chi, pr$psi, 1L)
  m2 <- .Call(C_qrmixed_gig_moment, pr$lam, pr$chi, pr$psi, 2L)
  if (abs(vt) < 1e-14 && is.finite(m1)) {
    v_eps <- (obj$sigma^2) * m1
  } else if (is.finite(m1) && is.finite(m2)) {
    v_eps <- (obj$sigma^2) * (vt^2 * max(m2 - m1^2, 0.0) + m1)
  } else {
    warning("Theoretical Z-GH error variance is infinite for these tail parameters; using sigma^2.",
            call. = FALSE)
    v_eps <- obj$sigma^2
  }
  all_ids <- rownames(obj$ranef)
  if (is.numeric(individuals)) {
    sel_ids <- all_ids[as.integer(individuals)]
  } else {
    sel_ids <- as.character(individuals)
  }
  if (anyNA(sel_ids) || !all(sel_ids %in% all_ids)) {
    stop("Invalid subject identifier(s) in 'individuals'.", call. = FALSE)
  }
  grp_chr <- as.character(obj$groups)
  mats <- lapply(sel_ids, function(sid) {
    idx <- which(grp_chr == sid)
    ni <- length(idx)
    Vc <- diag(v_eps, ni)
    if (type == "conditional") {
      return(Vc)
    }
    Zi <- obj$Z[idx, , drop = FALSE]
    Zi %*% obj$Psi %*% t(Zi) + Vc
  })
  names(mats) <- sel_ids
  if (length(mats) == 1L) mats[[1L]] else mats
}

#' @export
plot.qrMixed <- function(x, type = c("convergence", "weights", "envelope",
                                     "residuals", "qq_ranef", "ranef", "curves"),
                         label.id = TRUE,
                         engine = c("auto", "base", "ggplot2"), ...) {
  type <- match.arg(type)
  engine <- .resolve_plot_engine(engine)

  if (type == "ranef") {
    return(plot_ranef(x, engine = engine, ...))
  }

  if (type == "convergence") {
    k <- ncol(x$history$beta)
    n_it <- nrow(x$history$beta)
    it_seq <- seq_len(n_it)
    K1 <- if (!is.null(x$history$K1)) x$history$K1 else if (!is.null(x$K1)) x$K1 else NA_integer_
    has_alpha <- !is.null(x$history$alpha) && ncol(x$history$alpha) > 0L
    n_a <- if (has_alpha) ncol(x$history$alpha) else 0L

    if (engine == "ggplot2") {
      parts <- list()
      for (j in seq_len(k)) {
        parts[[length(parts) + 1L]] <- data.frame(
          iter = it_seq, value = x$history$beta[, j],
          param = sprintf("beta[%d]", j), stringsAsFactors = FALSE
        )
      }
      parts[[length(parts) + 1L]] <- data.frame(
        iter = it_seq, value = x$history$sigma,
        param = "sigma", stringsAsFactors = FALSE
      )
      if (isTRUE(x$estimate.nu)) {
        parts[[length(parts) + 1L]] <- data.frame(
          iter = it_seq, value = x$history$nu,
          param = "nu", stringsAsFactors = FALSE
        )
      }
      if (has_alpha) {
        for (r in seq_len(n_a)) {
          parts[[length(parts) + 1L]] <- data.frame(
            iter = it_seq, value = x$history$alpha[, r],
            param = sprintf("psi[%d]", r), stringsAsFactors = FALSE
          )
        }
      }
      df_c <- do.call(rbind, parts)
      df_c$param <- factor(df_c$param, levels = unique(df_c$param))
      g <- ggplot2::ggplot(df_c, ggplot2::aes(x = iter, y = value))
      if (is.finite(K1) && K1 < n_it) {
        g <- g + ggplot2::geom_vline(xintercept = K1, linetype = "dashed",
                                     colour = "#D62728", linewidth = 0.48)
      }
      g <- g +
        ggplot2::geom_line(colour = "#1B4F72", linewidth = 0.58) +
        ggplot2::facet_wrap(~ param, scales = "free_y", ncol = 3L,
                            labeller = ggplot2::labeller(param = ggplot2::label_parsed)) +
        ggplot2::labs(x = "Iteration", y = NULL,
                      title = sprintf("SAEM convergence (%s, p = %.2f)",
                                      toupper(x$family), x$p)) +
        .theme_qrmixed_gg(9.2)
      print(g)
      return(invisible(g))
    }

    np <- k + 1L + (if (x$estimate.nu) 1L else 0L) + n_a
    nc <- if (np <= 4L) 2L else 3L
    nr <- ceiling(np / nc)
    op <- graphics::par(mfrow = c(nr, nc), mar = c(3.2, 3.8, 2.0, 0.8))
    on.exit(graphics::par(op), add = TRUE)
    add_cut <- function() {
      if (is.finite(K1) && K1 < n_it) {
        graphics::abline(v = K1, lty = 2, col = "#D62728")
      }
    }
    for (j in seq_len(k)) {
      graphics::plot(it_seq, x$history$beta[, j], type = "l", xlab = "Iteration",
                     ylab = colnames(x$history$beta)[j], main = colnames(x$history$beta)[j])
      add_cut()
    }
    graphics::plot(it_seq, x$history$sigma, type = "l", xlab = "Iteration",
                   ylab = "sigma", main = "Scale (sigma)")
    add_cut()
    if (x$estimate.nu) {
      graphics::plot(it_seq, x$history$nu, type = "l", xlab = "Iteration",
                     ylab = "nu", main = "Shape (nu)")
      add_cut()
    }
    if (has_alpha) {
      for (r in seq_len(n_a)) {
        graphics::plot(it_seq, x$history$alpha[, r], type = "l", xlab = "Iteration",
                       ylab = colnames(x$history$alpha)[r],
                       main = colnames(x$history$alpha)[r])
        add_cut()
      }
    }
    return(invisible(x))
  }

  if (type == "weights") {
    inf <- influence_subjects(x, ...)
    w_thr <- attr(inf, "weight_threshold")
    m_thr <- attr(inf, "mahal_threshold")
    if (engine == "ggplot2") {
      g <- ggplot2::ggplot(inf, ggplot2::aes(x = mahalanobis, y = avg_weight, colour = flag)) +
        ggplot2::geom_hline(yintercept = w_thr, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
        ggplot2::geom_vline(xintercept = m_thr, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
        ggplot2::geom_point(size = 1.9, alpha = 0.85) +
        ggplot2::scale_colour_manual(values = c(
          "Regular" = "#1F77B4", "Low weight" = "#E67E22",
          "High Mahalanobis" = "#9467BD", "Both" = "#D62728"
        )) +
        ggplot2::labs(x = expression("Mahalanobis distance  " * hat(b)[i]^T * hat(Psi)^{-1} * hat(b)[i]),
                      y = expression("Average implicit weight  " * bar(omega)[i]),
                      title = sprintf("Subject influence (%s, p = %.2f)", toupper(x$family), x$p)) +
        .theme_qrmixed_gg()
      if (isTRUE(label.id)) {
        sub_lbl <- inf[inf$flag != "Regular", , drop = FALSE]
        if (nrow(sub_lbl) > 0L) {
          g <- g + ggplot2::geom_text(data = sub_lbl, ggplot2::aes(label = id),
                                      vjust = -0.6, size = 2.8, show.legend = FALSE)
        }
      }
      print(g)
      return(invisible(g))
    }
    op <- graphics::par(mar = c(4.2, 4.2, 2.5, 1.0))
    on.exit(graphics::par(op), add = TRUE)
    cols <- ifelse(inf$flag == "Regular", "#1F77B4", "#D62728")
    graphics::plot(inf$mahalanobis, inf$avg_weight, pch = 19, col = cols,
                   xlab = "Random-effects Mahalanobis distance",
                   ylab = "Average implicit weight",
                   main = sprintf("Subject influence (%s, p = %.2f)", toupper(x$family), x$p))
    graphics::abline(h = w_thr, v = m_thr, lty = 2, col = "grey55")
    if (isTRUE(label.id)) {
      sub_lbl <- inf[inf$flag != "Regular", , drop = FALSE]
      if (nrow(sub_lbl) > 0L) {
        graphics::text(sub_lbl$mahalanobis, sub_lbl$avg_weight, labels = sub_lbl$id,
                       pos = 3, cex = 0.72, col = "#A93226")
      }
    }
    return(invisible(inf))
  }

  if (type == "envelope") {
    env <- envelope.qrMixed(x, ...)
    if (engine == "ggplot2") {
      g <- ggplot2::ggplot(env, ggplot2::aes(x = theoretical)) +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper),
                             fill = "#1F77B4", alpha = 0.16) +
        ggplot2::geom_line(ggplot2::aes(y = median), colour = "grey50",
                           linetype = "dashed", linewidth = 0.45) +
        ggplot2::geom_point(ggplot2::aes(y = observed), size = 0.9,
                            alpha = 0.8, colour = "grey15") +
        ggplot2::labs(x = "Theoretical normal quantiles",
                      y = "Randomized quantile residuals",
                      title = sprintf("Simulated envelope (%s, p = %.2f)", toupper(x$family), x$p)) +
        .theme_qrmixed_gg()
      print(g)
      return(invisible(g))
    }
    op <- graphics::par(mar = c(4.2, 4.2, 2.5, 1.0))
    on.exit(graphics::par(op), add = TRUE)
    ylim <- range(c(env$lower, env$upper, env$observed))
    graphics::plot(env$theoretical, env$observed, pch = 19, cex = 0.65, ylim = ylim,
                   xlab = "Theoretical normal quantiles",
                   ylab = "Randomized quantile residuals",
                   main = sprintf("Simulated envelope (%s, p = %.2f)", toupper(x$family), x$p))
    graphics::polygon(c(env$theoretical, rev(env$theoretical)),
                      c(env$lower, rev(env$upper)),
                      col = "#1F77B430", border = NA)
    graphics::lines(env$theoretical, env$median, lty = 2, col = "grey45")
    graphics::points(env$theoretical, env$observed, pch = 19, cex = 0.65)
    return(invisible(env))
  }

  if (type == "residuals") {
    df_r <- data.frame(fitted = x$fitted.values,
                       resid = residuals.qrMixed(x, type = "quantile"))
    if (engine == "ggplot2") {
      g <- ggplot2::ggplot(df_r, ggplot2::aes(x = fitted, y = resid)) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55") +
        ggplot2::geom_point(size = 1.2, alpha = 0.7, colour = "#1F77B4") +
        ggplot2::labs(x = "Fitted values", y = "Randomized quantile residuals",
                      title = sprintf("Residuals vs fitted (%s, p = %.2f)", toupper(x$family), x$p)) +
        .theme_qrmixed_gg()
      print(g)
      return(invisible(g))
    }
    op <- graphics::par(mar = c(4.2, 4.2, 2.5, 1.0))
    on.exit(graphics::par(op), add = TRUE)
    graphics::plot(df_r$fitted, df_r$resid, pch = 19, cex = 0.7, col = "#1F77B4",
                   xlab = "Fitted values", ylab = "Randomized quantile residuals",
                   main = sprintf("Residuals vs fitted (%s, p = %.2f)", toupper(x$family), x$p))
    graphics::abline(h = 0, lty = 2, col = "grey55")
    return(invisible(df_r))
  }

  if (type == "qq_ranef") {
    q <- ncol(x$ranef)
    ids <- rownames(x$ranef)
    eff_names <- colnames(x$ranef)
    qq_list <- vector("list", q)
    for (r in seq_len(q)) {
      vals <- x$ranef[, r]
      ord <- order(vals)
      emp <- vals[ord]
      theo <- stats::qnorm(stats::ppoints(length(emp)))
      yq <- stats::quantile(emp, probs = c(0.25, 0.75), names = FALSE)
      xq <- stats::qnorm(c(0.25, 0.75))
      sl <- diff(yq) / diff(xq)
      ic <- yq[1L] - sl * xq[1L]
      ref_line <- ic + sl * theo
      is_out <- abs(theo) > stats::qnorm(0.975) |
        abs(emp - ref_line) > 2.0 * max(abs(sl), 1e-8)
      qq_list[[r]] <- data.frame(
        id = ids[ord],
        effect = eff_names[r],
        theo = theo,
        emp = emp,
        ref_line = ref_line,
        flag = is_out,
        stringsAsFactors = FALSE
      )
    }
    df_qq <- do.call(rbind, qq_list)
    df_qq$effect <- factor(df_qq$effect, levels = eff_names)

    if (engine == "ggplot2") {
      g <- ggplot2::ggplot(df_qq, ggplot2::aes(x = theo, y = emp)) +
        ggplot2::geom_line(ggplot2::aes(y = ref_line), colour = "#D62728",
                           linetype = "dashed", linewidth = 0.7) +
        ggplot2::geom_point(colour = "#1F77B4", size = 1.8, alpha = 0.85) +
        ggplot2::facet_wrap(~ effect, scales = "free_y", nrow = 1L) +
        ggplot2::labs(x = "Theoretical normal quantiles",
                      y = "Predicted random effects",
                      title = sprintf("Normal Q-Q of random effects (%s, p = %.2f)",
                                      toupper(x$family), x$p)) +
        .theme_qrmixed_gg()
      if (isTRUE(label.id)) {
        sub_out <- df_qq[df_qq$flag, , drop = FALSE]
        if (nrow(sub_out) > 0L) {
          g <- g + ggplot2::geom_text(data = sub_out, ggplot2::aes(label = id),
                                      vjust = -0.55, size = 2.6,
                                      colour = "#A93226", show.legend = FALSE)
        }
      }
      print(g)
      return(invisible(g))
    }

    op <- graphics::par(mfrow = c(1L, q), mar = c(4.0, 3.8, 2.5, 0.8))
    on.exit(graphics::par(op), add = TRUE)
    for (r in seq_len(q)) {
      sub <- df_qq[df_qq$effect == eff_names[r], , drop = FALSE]
      graphics::plot(sub$theo, sub$emp, pch = 19, cex = 0.8, col = "#1F77B4",
                     xlab = "Theoretical normal quantiles",
                     ylab = "Predicted random effects",
                     main = sprintf("Normal Q-Q: %s", eff_names[r]))
      graphics::lines(sub$theo, sub$ref_line, col = "#D62728", lwd = 1.4, lty = 2)
      if (isTRUE(label.id)) {
        sub_out <- sub[sub$flag, , drop = FALSE]
        if (nrow(sub_out) > 0L) {
          graphics::text(sub_out$theo, sub_out$emp, labels = sub_out$id,
                         pos = 3, cex = 0.72, col = "#A93226")
        }
      }
    }
    return(invisible(df_qq))
  }

  # type == "curves"
  if (x$model_type != "NLMM") {
    stop("type = 'curves' is designed for NLMM objects.", call. = FALSE)
  }
  ord <- order(x$x)
  df_c <- data.frame(Time = x$x[ord], y = x$y[ord], grp = as.character(x$groups[ord]),
                     fitted = predict(x, level = "population")[ord])
  if (engine == "ggplot2") {
    g <- ggplot2::ggplot(df_c, ggplot2::aes(x = Time)) +
      ggplot2::geom_line(ggplot2::aes(y = y, group = grp), colour = "grey75", linewidth = 0.35) +
      ggplot2::geom_point(ggplot2::aes(y = y), colour = "grey55", size = 0.7) +
      ggplot2::geom_line(ggplot2::aes(y = fitted), colour = "#D62728", linewidth = 0.95) +
      ggplot2::labs(x = "x", y = "y",
                    title = sprintf("Fitted curve (%s, p = %.2f)", toupper(x$family), x$p)) +
      .theme_qrmixed_gg()
    print(g)
    return(invisible(g))
  }
  graphics::plot(df_c$Time, df_c$y, pch = 19, cex = 0.65, col = "grey65",
                 xlab = "x", ylab = "y",
                 main = sprintf("Fitted curve (%s, p = %.2f)", toupper(x$family), x$p))
  graphics::lines(df_c$Time, df_c$fitted, col = "#D62728", lwd = 2.0)
  invisible(df_c)
}

#' @export
print.qrMixed_list <- function(x, digits = 4L, ...) {
  p_vec <- attr(x, "p")
  cat(sprintf("Multi-quantile Z-GH %s (%s, %s)\n",
              attr(x, "model_type"), toupper(attr(x, "family")), attr(x, "covariance")))
  cat(sprintf("Quantiles (%d): %s\n", length(x), paste(sprintf("%.2f", p_vec), collapse = ", ")))
  cat("\nFixed-effect estimates:\n")
  print(round(coef.qrMixed_list(x), digits))
  invisible(x)
}

#' @export
summary.qrMixed_list <- function(object, ...) {
  p_vec <- attr(object, "p")
  tab <- data.frame(
    p = p_vec,
    sigma = vapply(object, function(f) f$sigma, numeric(1L)),
    nu = vapply(object, function(f) f$nu, numeric(1L)),
    logLik = vapply(object, function(f) f$loglik, numeric(1L)),
    AIC = vapply(object, function(f) f$aic, numeric(1L)),
    BIC = vapply(object, function(f) f$bic, numeric(1L)),
    converged = vapply(object, function(f) f$converged, logical(1L)),
    row.names = NULL
  )
  out <- list(
    model_type = attr(object, "model_type"),
    family = attr(object, "family"),
    covariance = attr(object, "covariance"),
    coef = coef.qrMixed_list(object),
    criteria = tab
  )
  class(out) <- "summary.qrMixed_list"
  out
}

#' @export
print.summary.qrMixed_list <- function(x, digits = 4L, ...) {
  cat(sprintf("Multi-quantile Z-GH %s | family = %s | cov = %s\n",
              x$model_type, toupper(x$family), x$covariance))
  cat(strrep("-", 60), "\nFixed effects:\n", sep = "")
  print(round(x$coef, digits))
  cat("\nFit criteria across quantiles:\n")
  cr <- x$criteria
  cr$sigma <- round(cr$sigma, digits)
  cr$nu <- round(cr$nu, digits)
  cr$logLik <- round(cr$logLik, 2)
  cr$AIC <- round(cr$AIC, 2)
  cr$BIC <- round(cr$BIC, 2)
  print(cr, row.names = FALSE)
  invisible(x)
}

#' @export
coef.qrMixed_list <- function(object, ...) {
  mat <- do.call(rbind, lapply(object, function(f) f$beta))
  rownames(mat) <- sprintf("p=%.2f", attr(object, "p"))
  mat
}

#' @export
confint.qrMixed_list <- function(object, parm, level = 0.95, ...) {
  out <- lapply(object, confint.qrMixed, parm = parm, level = level)
  names(out) <- sprintf("p=%.2f", attr(object, "p"))
  out
}

#' @export
logLik.qrMixed_list <- function(object, ...) {
  vals <- vapply(object, function(f) f$loglik, numeric(1L))
  names(vals) <- sprintf("p=%.2f", attr(object, "p"))
  vals
}

#' @export
AIC.qrMixed_list <- function(object, ..., k = 2) {
  vals <- vapply(object, function(f) -2.0 * f$loglik + k * f$npar, numeric(1L))
  names(vals) <- sprintf("p=%.2f", attr(object, "p"))
  vals
}

#' @export
BIC.qrMixed_list <- function(object, ...) {
  AIC.qrMixed_list(object, k = log(object[[1L]]$N))
}

#' @export
envelope.qrMixed_list <- function(object, B = 100L, level = 0.95, ...) {
  p_vec <- attr(object, "p")
  do.call(rbind, lapply(seq_along(object), function(i) {
    e <- envelope.qrMixed(object[[i]], B = B, level = level)
    e$p <- p_vec[i]
    e
  }))
}

#' @export
plot.qrMixed_list <- function(x, type = c("profiles", "curves", "subjects", "aic"),
                              ids = NULL, n.subjects = 12L, x_var = NULL,
                              engine = c("auto", "base", "ggplot2"), ...) {
  type <- match.arg(type)
  engine <- .resolve_plot_engine(engine)
  p_vec <- attr(x, "p")

  if (type == "subjects") {
    sc <- subject_curves(x, ids = ids, n.subjects = n.subjects, x_var = x_var)
    return(plot.qrMixed_subjects(sc, engine = engine, ...))
  }

  if (type == "aic") {
    df_a <- data.frame(
      p = p_vec,
      AIC = vapply(x, function(f) f$aic, numeric(1L)),
      BIC = vapply(x, function(f) f$bic, numeric(1L))
    )
    if (engine == "ggplot2") {
      df_l <- rbind(
        data.frame(p = df_a$p, Criterion = "AIC", value = df_a$AIC),
        data.frame(p = df_a$p, Criterion = "BIC", value = df_a$BIC)
      )
      g <- ggplot2::ggplot(df_l, ggplot2::aes(x = p, y = value, colour = Criterion)) +
        ggplot2::geom_line(linewidth = 0.85) +
        ggplot2::geom_point(size = 2.1) +
        ggplot2::scale_colour_manual(values = c("AIC" = "#1F77B4", "BIC" = "#D62728")) +
        ggplot2::labs(x = "Quantile level p", y = "Information criterion",
                      title = sprintf("%s (%s)", toupper(attr(x, "family")), attr(x, "covariance"))) +
        .theme_qrmixed_gg()
      print(g)
      return(invisible(g))
    }
    graphics::plot(df_a$p, df_a$AIC, type = "b", pch = 19, col = "#1F77B4",
                   ylim = range(c(df_a$AIC, df_a$BIC)),
                   xlab = "Quantile p", ylab = "AIC / BIC")
    graphics::lines(df_a$p, df_a$BIC, type = "b", pch = 17, col = "#D62728")
    graphics::legend("topleft", legend = c("AIC", "BIC"),
                     col = c("#1F77B4", "#D62728"), pch = c(19, 17), bty = "n")
    return(invisible(df_a))
  }

  if (type == "curves") {
    if (attr(x, "model_type") != "NLMM") {
      stop("type = 'curves' is designed for NLMM objects.", call. = FALSE)
    }
    base_fit <- x[[1L]]
    ord <- order(base_fit$x)
    x_ord <- base_fit$x[ord]
    df_obs <- data.frame(Time = x_ord, y = base_fit$y[ord], grp = as.character(base_fit$groups[ord]))
    df_c <- do.call(rbind, lapply(seq_along(x), function(i) {
      data.frame(Time = x_ord, p_lab = sprintf("p = %.2f", p_vec[i]),
                 value = predict(x[[i]], level = "population")[ord])
    }))
    df_c$p_lab <- factor(df_c$p_lab, levels = sprintf("p = %.2f", sort(p_vec)))
    sty <- .quantile_style(sort(p_vec))
    if (engine == "ggplot2") {
      g <- ggplot2::ggplot() +
        ggplot2::geom_line(data = df_obs, ggplot2::aes(x = Time, y = y, group = grp),
                           colour = "grey80", linewidth = 0.35) +
        ggplot2::geom_line(data = df_c,
                           ggplot2::aes(x = Time, y = value, colour = p_lab,
                                        linewidth = p_lab, linetype = p_lab)) +
        .quantile_scales(sty) +
        ggplot2::labs(x = "x", y = "y", colour = NULL, linewidth = NULL,
                      linetype = NULL) +
        .theme_qrmixed_gg() +
        ggplot2::theme(legend.key.width = ggplot2::unit(2.2, "lines"))
      print(g)
      return(invisible(g))
    }
    graphics::plot(df_obs$Time, df_obs$y, pch = 19, cex = 0.55, col = "grey75",
                   xlab = "x", ylab = "y")
    for (j in seq_along(levels(df_c$p_lab))) {
      sub <- df_c[df_c$p_lab == levels(df_c$p_lab)[j], , drop = FALSE]
      graphics::lines(sub$Time, sub$value, col = sty$colour[j], lwd = sty$lwd[j],
                      lty = sty$linetype[j])
    }
    graphics::legend("topleft", legend = levels(df_c$p_lab), col = sty$colour,
                     lwd = sty$lwd, lty = sty$linetype, bty = "n")
    return(invisible(df_c))
  }

  # type == "profiles"
  cf <- coef.qrMixed_list(x)
  se <- do.call(rbind, lapply(x, function(f) f$se.beta))
  k <- ncol(cf)
  lim <- .profile_limits(cf, se)
  if (engine == "ggplot2") {
    df_lim <- data.frame(
      p = p_vec[1L],
      param = factor(rep(colnames(cf), each = 2L), levels = colnames(cf)),
      est = as.vector(lim)
    )
    df_p <- do.call(rbind, lapply(seq_len(k), function(j) {
      data.frame(
        p = p_vec,
        param = colnames(cf)[j],
        est = cf[, j],
        lo = cf[, j] - 1.959964 * se[, j],
        hi = cf[, j] + 1.959964 * se[, j],
        stringsAsFactors = FALSE
      )
    }))
    df_p$param <- factor(df_p$param, levels = colnames(cf))
    g <- ggplot2::ggplot(df_p, ggplot2::aes(x = p, y = est)) +
      ggplot2::geom_blank(data = df_lim) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi), fill = "#1F77B4", alpha = 0.18) +
      ggplot2::geom_line(colour = "#1F77B4", linewidth = 0.85) +
      ggplot2::geom_point(colour = "#1F77B4", size = 1.9) +
      ggplot2::facet_wrap(~ param, scales = "free_y", nrow = 1L) +
      ggplot2::labs(x = "Quantile level p", y = "Estimate (95% CI)") +
      .theme_qrmixed_gg()
    print(g)
    return(invisible(g))
  }

  nr <- ceiling(k / 2L)
  op <- graphics::par(mfrow = c(nr, min(k, 2L)), mar = c(4.0, 4.0, 2.2, 1.0))
  on.exit(graphics::par(op), add = TRUE)
  for (j in seq_len(k)) {
    lo <- cf[, j] - 1.959964 * se[, j]
    hi <- cf[, j] + 1.959964 * se[, j]
    graphics::plot(p_vec, cf[, j], type = "b", pch = 19, ylim = lim[, j],
                   xlab = "Quantile p", ylab = colnames(cf)[j], main = colnames(cf)[j])
    graphics::polygon(c(p_vec, rev(p_vec)), c(lo, rev(hi)), col = "#1F77B428", border = NA)
    graphics::lines(p_vec, cf[, j], type = "b", pch = 19)
  }
  invisible(x)
}

# Vertical limits (2 x k) of the coefficient profiles. Every panel spans the same
# number of average band widths, so the confidence bands have the same height in
# all of them and a flat profile does not fill its panel. The common share of the
# panel is set by the coefficient that changes most with p, and is at least 0.2.
.profile_limits <- function(cf, se, z = 1.959964) {
  lim <- vapply(seq_len(ncol(cf)), function(j) {
    v <- c(cf[, j] - z * se[, j], cf[, j] + z * se[, j], cf[, j])
    range(v[is.finite(v)])
  }, numeric(2L))
  width <- vapply(seq_len(ncol(cf)), function(j) {
    mean(2.0 * z * se[is.finite(se[, j]), j])
  }, numeric(1L))
  span <- lim[2L, ] - lim[1L, ]
  ok <- is.finite(width) & width > 0.0 & span > 0.0
  if (!any(ok)) return(lim)
  share <- max(min(width[ok] / span[ok]), 0.2)
  new_span <- span
  new_span[ok] <- pmax(span[ok], width[ok] / share)
  mid <- colMeans(lim)
  rbind(mid - new_span / 2.0, mid + new_span / 2.0)
}
