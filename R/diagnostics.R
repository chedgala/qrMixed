# High-level diagnostic, comparison, template, and plotting helpers for qrMixed

utils::globalVariables(c("theoretical", "lower", "upper", "median", "observed",
                          "Model", "z", "value", "p_lab", "family",
                          "mahalanobis", "avg_weight", "flag", "id",
                          "fitted", "resid", "est", "lo", "hi", "p",
                          "param", "Time", "y", "grp", "AIC", "BIC", "Criterion",
                          "x", "pred", "ribbon_lo", "ribbon_hi", "iter",
                          "estimate", "rank_idx", "sig_flag", "effect",
                          "lag", "bound_lo", "bound_hi", "theo", "emp",
                          "ref_line", "bin_x", "q_lab", "facet_var"))

#' Built-in Nonlinear Mixed-Effects Model Templates
#'
#' Convenience constructors returning ready-to-use \code{exprNL} expressions
#' for common mechanistic growth and pharmacokinetic models compatible with
#' \code{\link{qr_nlmm}}.
#'
#' @param covar Logical; for \code{nlmm_logistic}, include an additive shift
#'   \code{fixed[4] * covar[1]} on the asymptote parameter? Default \code{FALSE}.
#' @param q Integer number of random effects for \code{nlmm_logistic}:
#'   \code{2} (asymptote and inflection, default) or \code{3} (adding a random
#'   scale parameter).
#' @return An R \code{expression} suitable for passing as \code{exprNL} to
#'   \code{\link{qr_nlmm}}.
#' @export
nlmm_logistic <- function(covar = FALSE, q = 2L) {
  q <- as.integer(q)
  if (!(q %in% c(2L, 3L))) {
    stop("'q' must be 2 or 3 for nlmm_logistic().", call. = FALSE)
  }
  if (isTRUE(covar)) {
    if (q == 3L) {
      return(expression((fixed[1] + fixed[4] * covar[1] + random[1]) /
                          (1 + exp(-(x - (fixed[2] + random[2])) / (fixed[3] + random[3])))))
    }
    return(expression((fixed[1] + fixed[4] * covar[1] + random[1]) /
                        (1 + exp(-(x - (fixed[2] + random[2])) / fixed[3]))))
  }
  if (q == 3L) {
    return(expression((fixed[1] + random[1]) /
                        (1 + exp(-(x - (fixed[2] + random[2])) / (fixed[3] + random[3])))))
  }
  expression((fixed[1] + random[1]) /
               (1 + exp(-(x - (fixed[2] + random[2])) / fixed[3])))
}

#' @rdname nlmm_logistic
#' @export
nlmm_biexp <- function() {
  expression((fixed[1] + random[1]) * exp(-exp(fixed[2] + random[2]) * x) +
               (fixed[3] + random[3]) * exp(-0.12 * x))
}

#' @rdname nlmm_logistic
#' @export
nlmm_asymp <- function() {
  expression((fixed[1] + random[1]) -
               (fixed[1] + random[1] - fixed[2]) * exp(-exp(fixed[3]) * x))
}

#' Compare Competing Z-GH Error Families
#'
#' Fits multiple Z-GH subfamilies to the same model specification and returns a
#' side-by-side comparison table containing log-likelihood, AIC, BIC, estimated
#' shape parameter, and nested likelihood ratio test (LRT) of Z-VG versus ALD
#' when both are included.
#'
#' @param y Response vector or formula passed to \code{\link{qr_lmm}} or
#'   \code{\link{qr_nlmm}}.
#' @param ... Additional arguments passed to \code{\link{qr_lmm}} or
#'   \code{\link{qr_nlmm}} (do not supply \code{family}).
#' @param families Character vector of Z-GH families to compare.
#' @param model Character string: \code{"lmm"} (default) or \code{"nlmm"}.
#' @return An object of class \code{"qrMixed_compare"} containing \code{table}
#'   (data frame of selection criteria) and \code{fits} (named list of fitted
#'   model objects).
#' @export
compare_families <- function(y, ...,
                             families = c("ald", "zvg", "zghst", "znig"),
                             model = c("lmm", "nlmm")) {
  model <- match.arg(model)
  families <- unique(tolower(families))
  if (length(families) < 2L) {
    stop("Supply at least two families to compare.", call. = FALSE)
  }
  dots <- list(...)
  if ("family" %in% names(dots)) {
    stop("Remove 'family' from '...'; use the 'families' argument instead.", call. = FALSE)
  }
  if (!is.null(dots$p) && length(dots$p) != 1L) {
    stop("'compare_families' requires a single quantile level 'p'.", call. = FALSE)
  }

  fitter <- if (model == "lmm") qr_lmm else qr_nlmm
  fits <- vector("list", length(families))
  names(fits) <- families
  for (i in seq_along(families)) {
    args <- c(list(y = y, family = families[i]), dots)
    if (is.null(args$verbose)) args$verbose <- FALSE
    fits[[i]] <- do.call(fitter, args)
  }

  tab <- data.frame(
    Family = toupper(families),
    df = vapply(fits, function(f) f$npar, integer(1L)),
    logLik = vapply(fits, function(f) f$loglik, numeric(1L)),
    AIC = vapply(fits, function(f) f$aic, numeric(1L)),
    BIC = vapply(fits, function(f) f$bic, numeric(1L)),
    nu = vapply(fits, function(f) f$nu, numeric(1L)),
    LRT_vs_ALD = NA_real_,
    p_value = NA_real_,
    row.names = NULL,
    stringsAsFactors = FALSE
  )
  if ("ald" %in% families && "zvg" %in% families) {
    i_a <- match("ald", families)
    i_v <- match("zvg", families)
    lrt <- max(2.0 * (fits[[i_v]]$loglik - fits[[i_a]]$loglik), 0.0)
    tab$LRT_vs_ALD[i_v] <- lrt
    tab$p_value[i_v] <- stats::pchisq(lrt, df = 1, lower.tail = FALSE)
  }
  tab$delta_AIC <- tab$AIC - min(tab$AIC)
  tab <- tab[order(tab$AIC), , drop = FALSE]
  rownames(tab) <- NULL

  out <- list(table = tab, fits = fits, kind = "family",
              p = fits[[1L]]$p, model_type = fits[[1L]]$model_type)
  class(out) <- "qrMixed_compare"
  out
}

#' Compare Random-Effects Covariance Structures
#'
#' Re-fits a fitted \code{qrMixed} object across competing random-effects
#' covariance structures (\code{pdSymm}, \code{pdDiag}, \code{pdIdent},
#' \code{pdCompSymm}) and summarizes log-likelihood, AIC, and BIC.
#'
#' @param object A fitted \code{qrMixed} object.
#' @param structures Character vector of covariance structures to compare.
#' @return An object of class \code{"qrMixed_compare"}.
#' @export
compare_covariances <- function(object,
                                structures = c("pdSymm", "pdDiag", "pdIdent", "pdCompSymm")) {
  if (!inherits(object, "qrMixed")) {
    stop("'object' must be a fitted 'qrMixed' object.", call. = FALSE)
  }
  structures <- unique(structures)
  fits <- vector("list", length(structures))
  names(fits) <- structures

  for (i in seq_along(structures)) {
    cs <- structures[i]
    if (object$model_type == "LMM") {
      fits[[i]] <- qr_lmm.default(
        y = object$y, x = object$X, z = object$Z, groups = object$groups,
        p = object$p, family = object$family, covariance = cs,
        nu = if (object$estimate.nu) NULL else object$nu,
        estimate.nu = object$estimate.nu, nu.grid = object$nu.grid,
        verbose = FALSE
      )
    } else {
      fits[[i]] <- qr_nlmm.default(
        y = object$y, x = object$x, groups = object$groups,
        initial = unname(object$beta), exprNL = object$exprNL,
        q = ncol(object$ranef), covar = object$covar,
        p = object$p, family = object$family, covariance = cs,
        nu = if (object$estimate.nu) NULL else object$nu,
        estimate.nu = object$estimate.nu, nu.grid = object$nu.grid,
        verbose = FALSE
      )
    }
  }

  tab <- data.frame(
    Structure = structures,
    df = vapply(fits, function(f) f$npar, integer(1L)),
    logLik = vapply(fits, function(f) f$loglik, numeric(1L)),
    AIC = vapply(fits, function(f) f$aic, numeric(1L)),
    BIC = vapply(fits, function(f) f$bic, numeric(1L)),
    nu = vapply(fits, function(f) f$nu, numeric(1L)),
    delta_BIC = NA_real_,
    row.names = NULL,
    stringsAsFactors = FALSE
  )
  tab$delta_BIC <- tab$BIC - min(tab$BIC)
  tab <- tab[order(tab$BIC), , drop = FALSE]
  rownames(tab) <- NULL

  out <- list(table = tab, fits = fits, kind = "covariance",
              p = object$p, model_type = object$model_type)
  class(out) <- "qrMixed_compare"
  out
}

#' @export
print.qrMixed_compare <- function(x, digits = 3L, ...) {
  lbl <- if (x$kind == "family") "Error Family" else "Covariance Structure"
  cat(sprintf("Z-GH Quantile %s - %s Comparison (p = %.2f)\n",
              x$model_type, lbl, x$p))
  cat(strrep("-", 62), "\n", sep = "")
  tb <- x$table
  num_cols <- vapply(tb, is.numeric, logical(1L))
  tb[num_cols] <- lapply(tb[num_cols], function(col) {
    ifelse(is.finite(col), round(col, digits), NA_real_)
  })
  print(tb, row.names = FALSE)
  invisible(x)
}

#' @export
plot.qrMixed_compare <- function(x, B = 100L, level = 0.95,
                                 engine = c("auto", "base", "ggplot2"),
                                 ncol = NULL, ...) {
  engine <- .resolve_plot_engine(engine)
  nms <- names(x$fits)
  k <- length(nms)
  # One row for up to three models, two rows otherwise
  if (is.null(ncol)) ncol <- if (k <= 3L) k else ceiling(k / 2)
  ncol <- as.integer(ncol)
  envs <- do.call(rbind, lapply(nms, function(nm) {
    e <- envelope.qrMixed(x$fits[[nm]], B = B, level = level)
    e$Model <- if (x$kind == "family") toupper(nm) else nm
    e
  }))
  envs$Model <- factor(envs$Model,
                       levels = if (x$kind == "family") toupper(nms) else nms)

  if (engine == "ggplot2") {
    p <- ggplot2::ggplot(envs, ggplot2::aes(x = theoretical)) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper),
                           fill = "#1F77B4", alpha = 0.16) +
      ggplot2::geom_line(ggplot2::aes(y = median), colour = "grey50",
                         linetype = "dashed", linewidth = 0.45) +
      ggplot2::geom_point(ggplot2::aes(y = observed), size = 0.9,
                          alpha = 0.8, colour = "grey15") +
      ggplot2::facet_wrap(~ Model, ncol = ncol) +
      ggplot2::labs(x = "Theoretical normal quantiles",
                    y = "Randomized quantile residuals",
                    title = sprintf("Simulated envelopes (p = %.2f)", x$p)) +
      .theme_qrmixed_gg()
    print(p)
    return(invisible(p))
  }

  op <- graphics::par(mfrow = c(ceiling(k / ncol), ncol),
                      mar = c(4.0, 3.8, 2.6, 0.8))
  on.exit(graphics::par(op), add = TRUE)
  for (nm in levels(envs$Model)) {
    sub <- envs[envs$Model == nm, , drop = FALSE]
    ylim <- range(c(sub$lower, sub$upper, sub$observed))
    graphics::plot(sub$theoretical, sub$observed, pch = 19, cex = 0.65,
                   ylim = ylim, xlab = "Theoretical quantiles",
                   ylab = "Quantile residuals", main = nm)
    graphics::polygon(c(sub$theoretical, rev(sub$theoretical)),
                      c(sub$lower, rev(sub$upper)),
                      col = "#1F77B430", border = NA)
    graphics::lines(sub$theoretical, sub$median, lty = 2, col = "grey45")
    graphics::points(sub$theoretical, sub$observed, pch = 19, cex = 0.65)
  }
  invisible(x)
}

#' Subject-Level Influence Diagnostics
#'
#' Computes subject-level average implicit robustness weights and squared
#' Mahalanobis distances of predicted random effects, flagging potential
#' outlying subjects or trajectories.
#'
#' @param object A fitted \code{qrMixed} object.
#' @param weight.prob Lower quantile threshold for average implicit weights
#'   (default \code{0.05}).
#' @param mahal.prob Upper chi-square probability threshold for squared
#'   Mahalanobis distances (default \code{0.95}).
#' @return A data frame sorted by \code{avg_weight} containing subject ID,
#'   \code{avg_weight}, \code{mahalanobis}, predicted random effects, and
#'   classification \code{flag}.
#' @export
influence_subjects <- function(object, weight.prob = 0.05, mahal.prob = 0.95) {
  if (!inherits(object, "qrMixed")) {
    stop("'object' must be a fitted 'qrMixed' object.", call. = FALSE)
  }
  q <- ncol(object$ranef)
  w_thr <- stats::quantile(object$subject.weights, probs = weight.prob, names = FALSE)
  m_thr <- stats::qchisq(mahal.prob, df = q)
  lo_w <- object$subject.weights <= w_thr
  hi_m <- object$mahalanobis >= m_thr
  flag <- ifelse(lo_w & hi_m, "Both",
          ifelse(lo_w, "Low weight",
          ifelse(hi_m, "High Mahalanobis", "Regular")))

  df <- data.frame(
    id = names(object$subject.weights),
    avg_weight = unname(object$subject.weights),
    mahalanobis = unname(object$mahalanobis),
    flag = flag,
    stringsAsFactors = FALSE
  )
  re_df <- as.data.frame(object$ranef)
  names(re_df) <- paste0("ranef_", colnames(object$ranef))
  df <- cbind(df, re_df)
  attr(df, "weight_threshold") <- w_thr
  attr(df, "mahal_threshold") <- m_thr
  df[order(df$avg_weight), , drop = FALSE]
}

#' Detect Quantile Crossing Across Fitted Quantile Levels
#'
#' Checks whether population-level fitted values from a multi-quantile
#' \code{qrMixed_list} object are non-decreasing in \code{p} across all
#' observed (or supplied) design points.
#'
#' @param object A \code{qrMixed_list} object containing at least two quantiles.
#' @param newdata Optional data frame at which to evaluate population curves.
#' @param tol Numerical tolerance for minor roundoff (default \code{1e-6}).
#' @return A list with logical \code{has_crossing}, integer \code{n_crossings},
#'   \code{max_violation}, and a summary data frame \code{pairs}.
#' @export
check_crossing <- function(object, newdata = NULL, tol = 1e-6) {
  if (!inherits(object, "qrMixed_list") || length(object) < 2L) {
    stop("'object' must be a 'qrMixed_list' with at least two quantiles.", call. = FALSE)
  }
  p_vec <- attr(object, "p")
  ord <- order(p_vec)
  p_ord <- p_vec[ord]
  preds <- vapply(ord, function(i) {
    predict(object[[i]], newdata = newdata, level = "population")
  }, numeric(if (is.null(newdata)) object[[1L]]$N else nrow(newdata)))

  pairs <- vector("list", length(p_ord) - 1L)
  total <- 0L
  max_viol <- 0.0
  for (j in seq_len(length(p_ord) - 1L)) {
    diff_j <- preds[, j + 1L] - preds[, j]
    n_c <- sum(diff_j < -tol, na.rm = TRUE)
    mv <- max(0.0, -min(diff_j, na.rm = TRUE))
    total <- total + n_c
    if (mv > max_viol) max_viol <- mv
    pairs[[j]] <- data.frame(
      p_low = p_ord[j],
      p_high = p_ord[j + 1L],
      n_crossings = n_c,
      max_violation = mv,
      stringsAsFactors = FALSE
    )
  }
  list(
    has_crossing = total > 0L,
    n_crossings = total,
    max_violation = max_viol,
    pairs = do.call(rbind, pairs)
  )
}

#' Monte Carlo Marginal Quantiles Integrating Random Effects
#'
#' Computes marginal predictive quantile curves from a fitted \code{qrMixed}
#' model by simulating random effects from \eqn{N_q(0, \hat{\Psi})} and
#' within-subject errors from the fitted Z-GH distribution.
#'
#' @param object A fitted \code{qrMixed} object.
#' @param newdata Optional data frame for prediction; if \code{NULL}, uses the
#'   original design data.
#' @param probs Numeric vector of marginal probabilities in \code{(0, 1)}.
#' @param B Number of Monte Carlo draws per row (default \code{1000}).
#' @return A data frame containing the marginal quantile estimates for each
#'   observation/grid row alongside the conditional (\code{b = 0}) prediction.
#' @export
marginal_quantiles <- function(object, newdata = NULL,
                               probs = c(0.10, 0.50, 0.90), B = 1000L) {
  if (!inherits(object, "qrMixed")) {
    stop("'object' must be a fitted 'qrMixed' object.", call. = FALSE)
  }
  probs <- .validate_prob(probs)
  B <- as.integer(B)
  q <- ncol(object$ranef)
  L_Psi <- t(chol(0.5 * (object$Psi + t(object$Psi)) + diag(1e-10, q)))
  b_sim <- matrix(stats::rnorm(B * q), nrow = B, ncol = q) %*% t(L_Psi)

  if (object$model_type == "LMM") {
    if (is.null(newdata)) {
      X_m <- object$X
      Z_m <- object$Z
    } else {
      if (is.null(object$formula_meta)) {
        stop("Fit 'qr_lmm' via formula interface when supplying 'newdata'.", call. = FALSE)
      }
      meta <- object$formula_meta
      tt <- stats::delete.response(meta$terms_x)
      X_m <- stats::model.matrix(tt, stats::model.frame(tt, data = newdata, xlev = meta$xlev_x))
      Z_m <- stats::model.matrix(meta$terms_z, stats::model.frame(meta$terms_z, data = newdata, xlev = meta$xlev_z))
    }
    n_row <- nrow(X_m)
    cond <- as.numeric(X_m %*% object$beta)
    eps <- rzgh(B, mu = 0, sigma = object$sigma, p = object$p,
                family = object$family, nu = object$nu)
    out_q <- matrix(NA_real_, nrow = n_row, ncol = length(probs))
    for (r in seq_len(n_row)) {
      ysim <- cond[r] + as.numeric(b_sim %*% Z_m[r, ]) + eps
      out_q[r, ] <- stats::quantile(ysim, probs = probs, names = FALSE)
    }
  } else {
    x_m <- if (is.null(newdata)) object$x else as.double(newdata[["x"]])
    cov_m <- if (object$nc > 0L) {
      if (is.null(newdata)) object$covar else as.matrix(newdata[, colnames(object$covar), drop = FALSE])
    } else NULL
    n_row <- length(x_m)
    cond <- predict(object, newdata = newdata, level = "population")
    eps <- rzgh(B, mu = 0, sigma = object$sigma, p = object$p,
                family = object$family, nu = object$nu)
    out_q <- matrix(NA_real_, nrow = n_row, ncol = length(probs))
    for (s in seq_len(B)) {
      covi_s <- if (object$nc > 0L) as.double(cov_m) else numeric(0L)
      pred_s <- .Call(C_qrmixed_eval_bc, x_m, object$beta, as.double(b_sim[s, ]),
                      covi_s, as.integer(object$nc),
                      object$bc$ops, object$bc$args, object$bc$consts)
      if (s == 1L) sim_mat <- matrix(0.0, nrow = n_row, ncol = B)
      sim_mat[, s] <- pred_s + eps[s]
    }
    for (r in seq_len(n_row)) {
      out_q[r, ] <- stats::quantile(sim_mat[r, ], probs = probs, names = FALSE)
    }
  }
  colnames(out_q) <- sprintf("q%.2f", probs)
  data.frame(conditional = cond, out_q, check.names = FALSE)
}

#' Plot Standardized Z-GH Densities, Implicit Weights, or Effective Influence
#'
#' Standalone exploratory graphic for inspecting the geometry and robustness
#' properties of canonical Z-GH subfamilies alongside the shifted normal and
#' ALD without fitting a model.
#'
#' @param p Numeric vector of quantile levels in \code{(0, 1)}.
#' @param families Character vector among \code{"normal"}, \code{"ald"},
#'   \code{"zvg"}, \code{"zghst"}, \code{"znig"}, \code{"zhd"}, \code{"zgh_half"}.
#' @param type Character string: \code{"density"}, \code{"weights"}, or
#'   \code{"influence"}.
#' @param nu Optional named numeric vector of shape parameters overriding
#'   canonical defaults.
#' @param z.range Numeric vector of length 2 for the horizontal range.
#' @param engine Plotting engine: \code{"auto"}, \code{"base"}, or \code{"ggplot2"}.
#' @return Invisibly returns the data frame (base) or \code{ggplot} object.
#' @export
plot_zgh <- function(p = c(0.10, 0.50, 0.90),
                     families = c("normal", "ald", "zvg", "zghst", "znig", "zhd"),
                     type = c("density", "weights", "influence"),
                     nu = NULL, z.range = NULL,
                     engine = c("auto", "base", "ggplot2")) {
  type <- match.arg(type)
  engine <- .resolve_plot_engine(engine)
  p <- .validate_prob(p)
  if (is.null(z.range)) {
    z.range <- if (type == "density") c(-4.5, 4.5) else c(-8, 8)
  }
  z_grid <- seq(z.range[1L], z.range[2L], length.out = 500L)
  nu_def <- c(ald = 1.0, zvg = 2.5, zghst = 4.0, znig = 1.5, zhd = 1.5, zgh_half = 1.5)
  if (!is.null(nu)) nu_def[names(nu)] <- nu

  rows <- vector("list", length(p) * length(families))
  idx <- 1L
  for (pv in p) {
    for (fm in tolower(families)) {
      if (fm == "normal") {
        mu0 <- stats::qnorm(1.0 - pv)
        val <- if (type == "density") stats::dnorm(z_grid, mean = mu0, sd = 1)
               else if (type == "weights") rep(1.0, length(z_grid))
               else z_grid - mu0
        lbl <- "Normal"
      } else {
        nv <- unname(nu_def[fm])
        zz <- if (fm == "ald" && type == "weights") z_grid[abs(z_grid) >= 0.08] else z_grid
        if (type == "density") {
          val <- dzgh(zz, mu = 0, sigma = 1, p = pv, family = fm, nu = nv)
        } else {
          w <- zgh_weights(zz, p = pv, family = fm, nu = nv)
          val <- if (type == "weights") w else zz * w - vartheta_p(pv, family = fm, nu = nv)
        }
        lbl <- if (fm == "ald") "ALD" else sprintf("%s (%.1f)", toupper(fm), nv)
        rows[[idx]] <- data.frame(p = pv, p_lab = sprintf("p = %.2f", pv),
                                  family = lbl, z = zz, value = val,
                                  stringsAsFactors = FALSE)
        idx <- idx + 1L
        next
      }
      rows[[idx]] <- data.frame(p = pv, p_lab = sprintf("p = %.2f", pv),
                                family = lbl, z = z_grid, value = val,
                                stringsAsFactors = FALSE)
      idx <- idx + 1L
    }
  }
  df <- do.call(rbind, rows)
  df$p_lab <- factor(df$p_lab, levels = sprintf("p = %.2f", p))
  ylab <- switch(type,
                 density = "Density f(z)",
                 weights = expression("Implicit weight (" * omega * ")"),
                 influence = expression("Effective influence (" * psi[p] * ")"))

  if (engine == "ggplot2") {
    g <- ggplot2::ggplot(df, ggplot2::aes(x = z, y = value, colour = family)) +
      ggplot2::geom_line(linewidth = 0.78) +
      ggplot2::facet_wrap(~ p_lab, nrow = 1L) +
      ggplot2::labs(x = "Standardized residual z", y = ylab, colour = NULL) +
      .theme_qrmixed_gg()
    print(g)
    return(invisible(g))
  }

  op <- graphics::par(mfrow = c(1L, length(p)), mar = c(4.0, 4.2, 2.4, 0.8))
  on.exit(graphics::par(op), add = TRUE)
  cols <- grDevices::palette.colors(length(unique(df$family)), palette = "Okabe-Ito")
  names(cols) <- unique(df$family)
  for (pl in levels(df$p_lab)) {
    sub <- df[df$p_lab == pl, , drop = FALSE]
    graphics::plot(NA, xlim = range(sub$z), ylim = range(sub$value, na.rm = TRUE),
                   xlab = "z", ylab = ylab, main = pl)
    for (fm_l in names(cols)) {
      sf <- sub[sub$family == fm_l, , drop = FALSE]
      graphics::lines(sf$z, sf$value, col = cols[fm_l], lwd = 1.8)
    }
  }
  graphics::legend("topright", legend = names(cols), col = cols, lwd = 1.8, cex = 0.75, bty = "n")
  invisible(df)
}

# Internal helper: pick ggplot2 when available and requested
.resolve_plot_engine <- function(engine = c("auto", "base", "ggplot2")) {
  engine <- match.arg(engine)
  if (engine == "auto") {
    return(if (requireNamespace("ggplot2", quietly = TRUE)) "ggplot2" else "base")
  }
  if (engine == "ggplot2" && !requireNamespace("ggplot2", quietly = TRUE)) {
    warning("Package 'ggplot2' is not installed; falling back to base graphics.", call. = FALSE)
    return("base")
  }
  engine
}

.theme_qrmixed_gg <- function(base_size = 10) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_line(colour = "grey80", linewidth = 0.32, linetype = "dotted"),
      panel.grid.minor = ggplot2::element_blank(),
      axis.line        = ggplot2::element_line(colour = "grey30", linewidth = 0.4),
      axis.ticks       = ggplot2::element_line(colour = "grey30", linewidth = 0.35),
      strip.background = ggplot2::element_rect(fill = "grey95", colour = NA),
      strip.text       = ggplot2::element_text(face = "bold", size = base_size - 0.2),
      legend.position  = "bottom",
      legend.title     = ggplot2::element_blank(),
      plot.title       = ggplot2::element_text(face = "bold", size = base_size + 0.5, hjust = 0.5)
    )
}

#' Subject-Level Conditional Quantile Trajectories (augPred Style)
#'
#' Computes observed trajectories and subject-specific conditional quantile
#' curves across one or more fitted quantile levels, inspired by
#' \code{nlme::augPred()}. Supports displaying all subjects, filtering explicit
#' subject identifiers via \code{ids}, or selecting a stratified subset
#' spanning the primary random effect.
#'
#' @param object A \code{"qrMixed"} or \code{"qrMixed_list"} object.
#' @param ids Optional vector of subject identifiers to display.
#' @param n.subjects Maximum number of subjects selected automatically when
#'   \code{ids} is \code{NULL}. Use \code{Inf} to include all subjects.
#' @param x_var Optional numeric vector or column name giving the primary
#'   horizontal-axis variable for LMM fits. Defaults to the first non-intercept
#'   column of \code{Z}, or observation order if \code{Z} is intercept-only.
#' @param n.grid Number of grid points per subject curve for NLMM fits.
#' @return An object of class \code{"qrMixed_subjects"} containing
#'   \code{observed}, \code{curves}, \code{model_type}, \code{family},
#'   \code{p}, and \code{ids}.
#' @export
subject_curves <- function(object, ids = NULL, n.subjects = 12L,
                           x_var = NULL, n.grid = 60L) {
  if (inherits(object, "qrMixed")) {
    fits <- list(object)
    p_vec <- object$p
  } else if (inherits(object, "qrMixed_list")) {
    fits <- unclass(object)
    p_vec <- attr(object, "p")
  } else {
    stop("'object' must be a 'qrMixed' or 'qrMixed_list' object.", call. = FALSE)
  }
  base_fit <- fits[[1L]]
  all_ids <- rownames(base_fit$ranef)
  n_tot <- length(all_ids)

  if (!is.null(ids)) {
    sel_chr <- as.character(ids)
    bad <- setdiff(sel_chr, all_ids)
    if (length(bad) > 0L) {
      stop(sprintf("Unknown subject id(s): %s", paste(bad, collapse = ", ")),
           call. = FALSE)
    }
    sel_ids <- sel_chr
  } else if (is.infinite(n.subjects) || as.integer(n.subjects) >= n_tot) {
    sel_ids <- all_ids
  } else {
    ns <- max(1L, as.integer(n.subjects))
    ord_re <- order(base_fit$ranef[, 1L])
    pos <- unique(round(seq(1, n_tot, length.out = ns)))
    sel_ids <- all_ids[ord_re[pos]]
  }

  grp_chr <- as.character(base_fit$groups)
  if (base_fit$model_type == "LMM") {
    if (is.numeric(x_var) && length(x_var) == base_fit$N) {
      x_all <- as.double(x_var)
      x_lab <- "x"
    } else if (is.character(x_var) && length(x_var) == 1L && x_var %in% colnames(base_fit$Z)) {
      x_all <- as.double(base_fit$Z[, x_var])
      x_lab <- x_var
    } else if (ncol(base_fit$Z) >= 2L) {
      x_all <- as.double(base_fit$Z[, 2L])
      x_lab <- colnames(base_fit$Z)[2L]
    } else {
      x_all <- seq_len(base_fit$N)
      x_lab <- "Observation"
    }
    obs_list <- list()
    crv_list <- list()
    for (sid in sel_ids) {
      idx <- which(grp_chr == sid)
      o <- order(x_all[idx])
      idx <- idx[o]
      obs_list[[sid]] <- data.frame(id = sid, x = x_all[idx], y = base_fit$y[idx],
                                    stringsAsFactors = FALSE)
      for (fi in seq_along(fits)) {
        ff <- fits[[fi]]
        crv_list[[length(crv_list) + 1L]] <- data.frame(
          id = sid, x = x_all[idx], p = p_vec[fi],
          p_lab = sprintf("p = %.2f", p_vec[fi]),
          pred = as.numeric(ff$fitted.values[idx]),
          stringsAsFactors = FALSE
        )
      }
    }
  } else {
    x_all <- as.double(base_fit$x)
    x_lab <- "x"
    ng <- max(15L, as.integer(n.grid))
    obs_list <- list()
    crv_list <- list()
    for (sid in sel_ids) {
      idx <- which(grp_chr == sid)
      o <- order(x_all[idx])
      idx <- idx[o]
      obs_list[[sid]] <- data.frame(id = sid, x = x_all[idx], y = base_fit$y[idx],
                                    stringsAsFactors = FALSE)
      xg <- seq(min(x_all[idx]), max(x_all[idx]), length.out = ng)
      if (base_fit$nc > 0L) {
        c_row <- base_fit$covar[idx[1L], , drop = FALSE]
        c_mat <- c_row[rep(1L, ng), , drop = FALSE]
        cov_vec <- as.double(c_mat)
      } else {
        cov_vec <- numeric(0L)
      }
      for (fi in seq_along(fits)) {
        ff <- fits[[fi]]
        bi <- as.double(ff$ranef[sid, ])
        pr <- as.numeric(.Call(C_qrmixed_eval_bc, xg, ff$beta, bi,
                               cov_vec, as.integer(ff$nc),
                               ff$bc$ops, ff$bc$args, ff$bc$consts))
        crv_list[[length(crv_list) + 1L]] <- data.frame(
          id = sid, x = xg, p = p_vec[fi],
          p_lab = sprintf("p = %.2f", p_vec[fi]),
          pred = pr, stringsAsFactors = FALSE
        )
      }
    }
  }

  obs_df <- do.call(rbind, obs_list)
  crv_df <- do.call(rbind, crv_list)
  obs_df$id <- factor(obs_df$id, levels = sel_ids)
  crv_df$id <- factor(crv_df$id, levels = sel_ids)
  p_ord <- sort(unique(p_vec))
  crv_df$p_lab <- factor(crv_df$p_lab, levels = sprintf("p = %.2f", p_ord))

  out <- list(
    observed = obs_df,
    curves = crv_df,
    model_type = base_fit$model_type,
    family = base_fit$family,
    p = p_ord,
    ids = sel_ids,
    x_lab = x_lab
  )
  class(out) <- "qrMixed_subjects"
  out
}

#' @export
print.qrMixed_subjects <- function(x, ...) {
  cat(sprintf("qrMixed subject trajectories (%s, %s)\n",
              x$model_type, toupper(x$family)))
  cat(sprintf("Subjects (%d): %s\n", length(x$ids),
              paste(utils::head(x$ids, 10L), collapse = ", ")))
  if (length(x$ids) > 10L) cat(sprintf("... (%d more)\n", length(x$ids) - 10L))
  cat(sprintf("Quantiles: %s\n", paste(sprintf("%.2f", x$p), collapse = ", ")))
  invisible(x)
}

#' @export
plot.qrMixed_subjects <- function(x, ncol = NULL, ribbon = TRUE,
                                  engine = c("auto", "base", "ggplot2"), ...) {
  engine <- .resolve_plot_engine(engine)
  ns <- length(x$ids)
  if (is.null(ncol)) {
    ncol <- if (ns <= 3L) ns else if (ns <= 6L) 3L else 4L
  }
  p_lvls <- levels(x$curves$p_lab)
  # The observed data are black here, so the median is orange
  sty <- .quantile_style(sort(unique(x$p)), median = "#E67E22")
  crv_df <- x$curves

  if (engine == "ggplot2") {
    g <- ggplot2::ggplot()
    if (isTRUE(ribbon) && length(x$p) >= 2L) {
      p_lo <- min(x$p)
      p_hi <- max(x$p)
      d_lo <- crv_df[abs(crv_df$p - p_lo) < 1e-8, c("id", "x", "pred")]
      d_hi <- crv_df[abs(crv_df$p - p_hi) < 1e-8, c("id", "x", "pred")]
      rib <- data.frame(id = d_lo$id, x = d_lo$x,
                        ribbon_lo = d_lo$pred, ribbon_hi = d_hi$pred)
      g <- g + ggplot2::geom_ribbon(
        data = rib,
        ggplot2::aes(x = x, ymin = ribbon_lo, ymax = ribbon_hi),
        fill = "#1B4F72", alpha = 0.06
      )
    }
    g <- g +
      ggplot2::geom_line(data = crv_df,
                         ggplot2::aes(x = x, y = pred, colour = p_lab,
                                      linewidth = p_lab, linetype = p_lab)) +
      ggplot2::geom_line(data = x$observed, ggplot2::aes(x = x, y = y),
                         colour = "#111111", linewidth = 0.78) +
      ggplot2::geom_point(data = x$observed, ggplot2::aes(x = x, y = y),
                          colour = "#111111", size = 1.65) +
      ggplot2::facet_wrap(~ id, ncol = as.integer(ncol), scales = "free_y") +
      .quantile_scales(sty) +
      ggplot2::labs(x = x$x_lab, y = "Response") +
      .theme_qrmixed_gg(9.5) +
      ggplot2::theme(legend.key.width = ggplot2::unit(2.2, "lines"))
    print(g)
    return(invisible(g))
  }

  nr <- ceiling(ns / ncol)
  op <- graphics::par(mfrow = c(nr, ncol), mar = c(3.6, 3.6, 2.2, 0.8))
  on.exit(graphics::par(op), add = TRUE)
  for (sid in x$ids) {
    ob <- x$observed[x$observed$id == sid, , drop = FALSE]
    cv <- crv_df[crv_df$id == sid, , drop = FALSE]
    yl <- range(c(ob$y, cv$pred), na.rm = TRUE)
    graphics::plot(ob$x, ob$y, type = "n", ylim = yl,
                   xlab = x$x_lab, ylab = "Response", main = sid)
    if (isTRUE(ribbon) && length(x$p) >= 2L) {
      p_lo <- min(x$p); p_hi <- max(x$p)
      d_lo <- cv[abs(cv$p - p_lo) < 1e-8, , drop = FALSE]
      d_hi <- cv[abs(cv$p - p_hi) < 1e-8, , drop = FALSE]
      graphics::polygon(c(d_lo$x, rev(d_hi$x)), c(d_lo$pred, rev(d_hi$pred)),
                        col = "#1B4F7210", border = NA)
    }
    for (pl in p_lvls) {
      sv <- cv[cv$p_lab == pl, , drop = FALSE]
      j <- match(pl, p_lvls)
      graphics::lines(sv$x, sv$pred, col = sty$colour[j], lwd = sty$lwd[j],
                      lty = sty$linetype[j])
    }
    graphics::lines(ob$x, ob$y, col = "#111111", lwd = 1.5)
    graphics::points(ob$x, ob$y, pch = 19, cex = 0.85, col = "#111111")
  }
  invisible(x)
}

#' Plot Full SAEM Convergence Trajectories
#'
#' Convenience wrapper around \code{plot(..., type = "convergence")} displaying
#' the complete iteration-by-iteration SAEM traces for fixed effects, scale
#' \eqn{\sigma}, shape \eqn{\nu} (when estimated), and all unique elements of
#' the random-effects covariance matrix \eqn{\Psi}. A vertical dashed line
#' marks the Phase-1/Phase-2 cut-point \eqn{K_1 = \lfloor c K \rfloor}.
#'
#' @param object A fitted \code{"qrMixed"} or \code{"qrMixed_list"} object.
#' @param p Optional scalar quantile level when \code{object} is a
#'   \code{"qrMixed_list"}. Defaults to the median (middle) fitted quantile.
#' @param engine Graphics backend: \code{"auto"}, \code{"base"}, or
#'   \code{"ggplot2"}.
#' @param ... Additional arguments forwarded to \code{\link{plot.qrMixed}}.
#' @return Invisibly returns the \code{ggplot} object (for \code{ggplot2}) or
#'   \code{object} (for \code{base}).
#' @export
plot_convergence <- function(object, p = NULL,
                             engine = c("auto", "base", "ggplot2"), ...) {
  if (inherits(object, "qrMixed")) {
    return(plot.qrMixed(object, type = "convergence", engine = engine, ...))
  }
  if (!inherits(object, "qrMixed_list")) {
    stop("'object' must be a 'qrMixed' or 'qrMixed_list' object.", call. = FALSE)
  }
  p_vec <- attr(object, "p")
  if (is.null(p)) {
    idx <- order(p_vec)[ceiling(length(p_vec) / 2L)]
  } else {
    if (!is.numeric(p) || length(p) != 1L || !is.finite(p)) {
      stop("'p' must be a single finite quantile level in (0, 1).", call. = FALSE)
    }
    diffs <- abs(p_vec - p)
    idx <- which.min(diffs)
    if (diffs[idx] > 1e-4) {
      stop(sprintf("Quantile p = %.4f not found in object (available: %s).",
                   p, paste(sprintf("%.2f", p_vec), collapse = ", ")),
           call. = FALSE)
    }
  }
  plot.qrMixed(object[[idx]], type = "convergence", engine = engine, ...)
}

#' Analytical Prediction Intervals for Subject Random Effects
#'
#' Computes closed-form conditional prediction intervals for each subject's
#' random effects using the posterior covariance matrix
#' \eqn{\mathrm{Var}(b_i \mid y_i, \hat{\theta})} returned by the SAEM engine
#' (instantaneous, without bootstrap).
#'
#' @param object A fitted model object.
#' @param ... Additional arguments passed to methods.
#' @return A data frame of class \code{"predint.qrMixed"}.
#' @export
predint <- function(object, ...) {
  UseMethod("predint")
}

#' @rdname predint
#' @param level Nominal prediction interval coverage in \code{(0, 1)}
#'   (default \code{0.95}).
#' @export
predint.qrMixed <- function(object, level = 0.95, ...) {
  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
      level <= 0 || level >= 1) {
    stop("'level' must be a single number strictly in (0, 1).", call. = FALSE)
  }
  z_crit <- stats::qnorm(1.0 - 0.5 * (1.0 - level))
  rcov <- .get_ranef_cov(object)
  re <- object$ranef
  ids <- rownames(re)
  effs <- colnames(re)
  q <- ncol(re)

  parts <- vector("list", q)
  for (r in seq_len(q)) {
    est <- as.numeric(re[, r])
    se <- sqrt(pmax(as.numeric(rcov[r, r, ]), 0.0))
    parts[[r]] <- data.frame(
      id = ids,
      effect = effs[r],
      estimate = est,
      se = se,
      lower = est - z_crit * se,
      upper = est + z_crit * se,
      stringsAsFactors = FALSE
    )
  }
  df <- do.call(rbind, parts)
  rownames(df) <- NULL
  attr(df, "level") <- level
  attr(df, "model_type") <- object$model_type
  attr(df, "family") <- object$family
  attr(df, "p") <- object$p
  class(df) <- c("predint.qrMixed", "data.frame")
  df
}

#' @export
print.predint.qrMixed <- function(x, digits = 4L, n = 12L, ...) {
  cat(sprintf("Analytical Random-Effects Prediction Intervals (level = %.0f%%)\n",
              100 * attr(x, "level")))
  df <- as.data.frame(x)
  num_cols <- c("estimate", "se", "lower", "upper")
  df[num_cols] <- lapply(df[num_cols], function(col) round(col, digits))
  n_show <- min(nrow(df), as.integer(n))
  print(df[seq_len(n_show), , drop = FALSE], row.names = FALSE)
  if (nrow(df) > n_show) {
    cat(sprintf("... (%d more rows)\n", nrow(df) - n_show))
  }
  invisible(x)
}

#' Caterpillar Plot of Subject Random Effects with Conditional Intervals
#'
#' Orders subjects by their predicted random effects and plots each estimate
#' with its analytical conditional prediction interval (inspired by
#' \code{lme4::dotplot(ranef(..., condVar = TRUE))}).
#'
#' @param object A fitted \code{"qrMixed"} object.
#' @param level Nominal interval coverage in \code{(0, 1)} (default \code{0.95}).
#' @param engine Graphics backend: \code{"auto"}, \code{"base"}, or
#'   \code{"ggplot2"}.
#' @param ... Additional graphical parameters (unused).
#' @return Invisibly returns the \code{ggplot} object or the
#'   \code{"predint.qrMixed"} data frame.
#' @export
plot_ranef <- function(object, level = 0.95,
                       engine = c("auto", "base", "ggplot2"), ...) {
  if (!inherits(object, "qrMixed")) {
    stop("'object' must be a fitted 'qrMixed' object.", call. = FALSE)
  }
  engine <- .resolve_plot_engine(engine)
  pi_df <- predint.qrMixed(object, level = level)
  eff_lvls <- unique(pi_df$effect)

  parts <- lapply(eff_lvls, function(ef) {
    sub <- pi_df[pi_df$effect == ef, , drop = FALSE]
    sub <- sub[order(sub$estimate), , drop = FALSE]
    sub$rank_idx <- seq_len(nrow(sub))
    sub$sig_flag <- ifelse(sub$lower > 0 | sub$upper < 0,
                           "Excludes 0", "Includes 0")
    sub
  })
  df_p <- do.call(rbind, parts)
  df_p$effect <- factor(df_p$effect, levels = eff_lvls)

  if (engine == "ggplot2") {
    g <- ggplot2::ggplot(df_p, ggplot2::aes(x = estimate, y = rank_idx,
                                            colour = sig_flag)) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                          colour = "grey45", linewidth = 0.5) +
      ggplot2::geom_segment(ggplot2::aes(x = lower, xend = upper,
                                         y = rank_idx, yend = rank_idx),
                            linewidth = 0.45, alpha = 0.8) +
      ggplot2::geom_point(size = 1.15) +
      ggplot2::scale_colour_manual(values = c("Includes 0" = "#1F77B4",
                                              "Excludes 0" = "#D62728")) +
      ggplot2::facet_wrap(~ effect, scales = "free", nrow = 1L) +
      ggplot2::labs(x = sprintf("Conditional random effect (%.0f%% PI)",
                                100 * level),
                    y = "Ordered subject rank",
                    title = sprintf("Random-effects caterpillar plot (%s, p = %.2f)",
                                    toupper(object$family), object$p)) +
      .theme_qrmixed_gg()
    print(g)
    return(invisible(g))
  }

  q <- length(eff_lvls)
  op <- graphics::par(mfrow = c(1L, q), mar = c(4.0, 3.8, 2.5, 0.8))
  on.exit(graphics::par(op), add = TRUE)
  for (ef in eff_lvls) {
    sub <- df_p[df_p$effect == ef, , drop = FALSE]
    cols <- ifelse(sub$sig_flag == "Excludes 0", "#D62728", "#1F77B4")
    xr <- range(c(sub$lower, sub$upper, 0.0), na.rm = TRUE)
    graphics::plot(sub$estimate, sub$rank_idx, type = "n", xlim = xr,
                   xlab = sprintf("Random effect (%.0f%% PI)", 100 * level),
                   ylab = "Ordered subject rank", main = ef)
    graphics::abline(v = 0, lty = 2, col = "grey45")
    graphics::segments(sub$lower, sub$rank_idx, sub$upper, sub$rank_idx,
                       col = cols, lwd = 1.1)
    graphics::points(sub$estimate, sub$rank_idx, pch = 19, cex = 0.65, col = cols)
  }
  invisible(pi_df)
}

#' Within-Subject Residual Autocorrelation Function (ACF)
#'
#' Computes the empirical autocorrelation function of residuals across pairs of
#' observations within the same subject (inspired by \code{nlme::ACF}).
#'
#' @param object A fitted model object.
#' @param maxLag Optional maximum lag integer.
#' @param ... Additional arguments passed to methods.
#' @return A data frame of class \code{"ACF.qrMixed"} with columns \code{lag},
#'   \code{ACF}, \code{n.used}, and \code{std.err}.
#' @export
ACF <- function(object, maxLag, ...) {
  UseMethod("ACF")
}

#' @rdname ACF
#' @param resType Residual type: \code{"quantile"} (default), \code{"pearson"},
#'   or \code{"raw"}.
#' @export
ACF.qrMixed <- function(object, maxLag,
                        resType = c("quantile", "pearson", "raw"), ...) {
  resType <- match.arg(resType)
  r <- residuals.qrMixed(object, type = resType, level = "subject")
  r <- r - mean(r, na.rm = TRUE)
  grp_chr <- as.character(object$groups)
  ids <- rownames(object$ranef)

  if (object$model_type == "LMM" && ncol(object$Z) >= 2L) {
    ord_var <- object$Z[, 2L]
  } else if (object$model_type == "NLMM" && !is.null(object$x)) {
    ord_var <- object$x
  } else {
    ord_var <- seq_len(object$N)
  }

  r_list <- lapply(ids, function(sid) {
    idx <- which(grp_chr == sid)
    idx <- idx[order(ord_var[idx])]
    r[idx]
  })
  max_ni <- max(lengths(r_list))
  if (missing(maxLag) || is.null(maxLag)) {
    maxLag <- max(0L, min(10L, max_ni - 1L))
  } else {
    maxLag <- max(0L, min(as.integer(maxLag), max_ni - 1L))
  }

  v0 <- mean(r^2, na.rm = TRUE)
  if (!is.finite(v0) || v0 <= 0.0) v0 <- 1.0
  lags <- 0L:maxLag
  acf_vals <- numeric(length(lags))
  n_used <- integer(length(lags))

  for (k_idx in seq_along(lags)) {
    lg <- lags[k_idx]
    if (lg == 0L) {
      acf_vals[k_idx] <- 1.0
      n_used[k_idx] <- sum(is.finite(r))
    } else {
      num <- 0.0
      cnt <- 0L
      for (ri in r_list) {
        m <- length(ri)
        if (m > lg) {
          a <- ri[seq_len(m - lg)]
          b <- ri[(1L + lg):m]
          ok <- is.finite(a) & is.finite(b)
          num <- num + sum(a[ok] * b[ok])
          cnt <- cnt + sum(ok)
        }
      }
      n_used[k_idx] <- cnt
      acf_vals[k_idx] <- if (cnt > 0L) max(min((num / cnt) / v0, 1.0), -1.0) else NA_real_
    }
  }

  df <- data.frame(
    lag = lags,
    ACF = acf_vals,
    n.used = n_used,
    std.err = 1.0 / sqrt(pmax(n_used, 1L))
  )
  attr(df, "resType") <- resType
  class(df) <- c("ACF.qrMixed", "data.frame")
  df
}

#' @export
print.ACF.qrMixed <- function(x, digits = 4L, ...) {
  cat(sprintf("Within-subject residual ACF (%s residuals)\n",
              attr(x, "resType")))
  df <- as.data.frame(x)
  df$ACF <- round(df$ACF, digits)
  df$std.err <- round(df$std.err, digits)
  print(df, row.names = FALSE)
  invisible(x)
}

#' @export
plot.ACF.qrMixed <- function(x, alpha = 0.05,
                             engine = c("auto", "base", "ggplot2"), ...) {
  engine <- .resolve_plot_engine(engine)
  z_b <- stats::qnorm(1.0 - 0.5 * alpha)
  df <- as.data.frame(x)
  df$bound_hi <- ifelse(df$lag == 0L, NA_real_, z_b * df$std.err)
  df$bound_lo <- ifelse(df$lag == 0L, NA_real_, -z_b * df$std.err)

  if (engine == "ggplot2") {
    df_b <- df[df$lag > 0L, , drop = FALSE]
    g <- ggplot2::ggplot(df, ggplot2::aes(x = lag, y = ACF)) +
      ggplot2::geom_hline(yintercept = 0, colour = "grey35", linewidth = 0.4)
    if (nrow(df_b) > 0L) {
      g <- g +
        ggplot2::geom_line(data = df_b, ggplot2::aes(y = bound_hi),
                           linetype = "dashed", colour = "#D62728", linewidth = 0.5) +
        ggplot2::geom_line(data = df_b, ggplot2::aes(y = bound_lo),
                           linetype = "dashed", colour = "#D62728", linewidth = 0.5)
    }
    g <- g +
      ggplot2::geom_segment(ggplot2::aes(x = lag, xend = lag, y = 0, yend = ACF),
                            colour = "#1F77B4", linewidth = 0.9) +
      ggplot2::geom_point(colour = "#1F77B4", size = 2.0) +
      ggplot2::labs(x = "Lag", y = "Autocorrelation",
                    title = sprintf("Within-subject ACF (%s residuals)",
                                    attr(x, "resType"))) +
      .theme_qrmixed_gg()
    print(g)
    return(invisible(g))
  }

  yl <- range(c(df$ACF, df$bound_lo, df$bound_hi, 0.0), na.rm = TRUE)
  graphics::plot(df$lag, df$ACF, type = "h", lwd = 2.0, col = "#1F77B4",
                 ylim = yl, xlab = "Lag", ylab = "Autocorrelation",
                 main = sprintf("Within-subject ACF (%s residuals)",
                                attr(x, "resType")))
  graphics::points(df$lag, df$ACF, pch = 19, col = "#1F77B4", cex = 0.85)
  graphics::abline(h = 0, col = "grey35")
  df_b <- df[df$lag > 0L, , drop = FALSE]
  if (nrow(df_b) > 0L) {
    graphics::lines(df_b$lag, df_b$bound_hi, lty = 2, col = "#D62728")
    graphics::lines(df_b$lag, df_b$bound_lo, lty = 2, col = "#D62728")
  }
  invisible(x)
}

#' Exploratory Longitudinal Profile Plot
#'
#' Visualizes raw longitudinal trajectories across subjects with optional
#' stratification facets, time-binned boxplots, and empirical quantile curves
#' prior to model fitting (inspired by \code{qrLMM::group.plot} and
#' \code{qrNLMM::group.plot}).
#'
#' @param data Data frame containing longitudinal observations.
#' @param y Response column name or formula of the form \code{y ~ x | groups}.
#' @param x Horizontal-axis variable column name (when \code{y} is a string).
#' @param groups Grouping/subject column name (when \code{y} is a string).
#' @param facet Optional column name for faceting panels.
#' @param boxplots Logical; overlay translucent boxplots per time bin?
#' @param n.bins Maximum number of bins when \code{x} has more than 12 unique values.
#' @param probs Empirical quantile probabilities overlaid as summary curves.
#' @param engine Graphics backend: \code{"auto"}, \code{"base"}, or
#'   \code{"ggplot2"}.
#' @param ... Additional arguments (unused).
#' @return Invisibly returns the \code{ggplot} object or plotted data frame.
#' @export
plot_profiles <- function(data, y, x = NULL, groups = NULL, facet = NULL,
                          boxplots = FALSE, n.bins = 8L,
                          probs = c(0.10, 0.50, 0.90),
                          engine = c("auto", "base", "ggplot2"), ...) {
  if (!is.data.frame(data)) stop("'data' must be a data frame.", call. = FALSE)
  engine <- .resolve_plot_engine(engine)
  probs <- .validate_prob(probs)

  if (inherits(y, "formula")) {
    if (length(y) != 3L) stop("Formula must be 'y ~ x | groups'.", call. = FALSE)
    y_col <- deparse(y[[2L]])
    rhs <- y[[3L]]
    if (!is.call(rhs) || !identical(rhs[[1L]], as.name("|"))) {
      stop("Formula RHS must include '|', e.g., y ~ x | id.", call. = FALSE)
    }
    x_col <- deparse(rhs[[2L]])
    g_col <- deparse(rhs[[3L]])
  } else {
    if (is.null(x) || is.null(groups)) {
      stop("Supply 'x' and 'groups' column names when 'y' is a character string.",
           call. = FALSE)
    }
    y_col <- as.character(y)[1L]
    x_col <- as.character(x)[1L]
    g_col <- as.character(groups)[1L]
  }
  req <- c(y_col, x_col, g_col, if (!is.null(facet)) as.character(facet)[1L])
  missing_c <- setdiff(req, names(data))
  if (length(missing_c) > 0L) {
    stop(sprintf("Column(s) not found in 'data': %s", paste(missing_c, collapse = ", ")),
         call. = FALSE)
  }

  df <- data.frame(
    y = as.double(data[[y_col]]),
    x = as.double(data[[x_col]]),
    grp = as.character(data[[g_col]]),
    facet_var = if (!is.null(facet)) as.character(data[[facet]]) else "All",
    stringsAsFactors = FALSE
  )
  df <- df[stats::complete.cases(df), , drop = FALSE]
  ux <- sort(unique(df$x))
  if (length(ux) <= 12L) {
    df$bin_x <- df$x
  } else {
    brks <- seq(min(df$x), max(df$x), length.out = as.integer(n.bins) + 1L)
    mids <- 0.5 * (brks[-1L] + brks[-length(brks)])
    df$bin_x <- mids[cut(df$x, breaks = brks, include.lowest = TRUE, labels = FALSE)]
  }

  q_rows <- list()
  for (fv in unique(df$facet_var)) {
    sf <- df[df$facet_var == fv, , drop = FALSE]
    for (bx in sort(unique(sf$bin_x))) {
      yv <- sf$y[sf$bin_x == bx]
      if (length(yv) < 2L) next
      qv <- stats::quantile(yv, probs = probs, names = FALSE)
      for (pi in seq_along(probs)) {
        q_rows[[length(q_rows) + 1L]] <- data.frame(
          facet_var = fv, bin_x = bx, p = probs[pi],
          q_lab = sprintf("p = %.2f", probs[pi]),
          value = qv[pi], stringsAsFactors = FALSE
        )
      }
    }
  }
  df_q <- if (length(q_rows) > 0L) do.call(rbind, q_rows) else NULL
  if (!is.null(df_q)) {
    df_q$q_lab <- factor(df_q$q_lab, levels = sprintf("p = %.2f", sort(probs)))
  }
  sty <- .quantile_style(sort(probs))

  if (engine == "ggplot2") {
    g <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y)) +
      ggplot2::geom_line(ggplot2::aes(group = grp), colour = "grey75",
                         linewidth = 0.38)
    if (isTRUE(boxplots)) {
      bw <- if (length(unique(df$bin_x)) > 1L) {
        0.55 * min(diff(sort(unique(df$bin_x))))
      } else {
        1.0
      }
      g <- g + ggplot2::geom_boxplot(
        ggplot2::aes(x = bin_x, group = factor(bin_x)),
        width = bw, fill = "grey90", alpha = 0.45, outlier.size = 0.6,
        linewidth = 0.35
      )
    }
    if (!is.null(df_q)) {
      g <- g + ggplot2::geom_line(
        data = df_q, ggplot2::aes(x = bin_x, y = value, colour = q_lab,
                                  linewidth = q_lab, linetype = q_lab)
      ) + .quantile_scales(sty)
    }
    if (!is.null(facet)) g <- g + ggplot2::facet_wrap(~ facet_var)
    g <- g + ggplot2::labs(x = x_col, y = y_col, colour = NULL,
                           linewidth = NULL, linetype = NULL) +
      .theme_qrmixed_gg() +
      ggplot2::theme(legend.key.width = ggplot2::unit(2.2, "lines"))
    print(g)
    return(invisible(g))
  }

  f_lvls <- unique(df$facet_var)
  op <- graphics::par(mfrow = c(1L, length(f_lvls)), mar = c(4.0, 4.0, 2.4, 0.8))
  on.exit(graphics::par(op), add = TRUE)
  for (fv in f_lvls) {
    sf <- df[df$facet_var == fv, , drop = FALSE]
    graphics::plot(sf$x, sf$y, type = "n", xlab = x_col, ylab = y_col,
                   main = if (is.null(facet)) "Longitudinal profiles" else fv)
    for (gid in unique(sf$grp)) {
      sg <- sf[sf$grp == gid, , drop = FALSE]
      sg <- sg[order(sg$x), , drop = FALSE]
      graphics::lines(sg$x, sg$y, col = "grey75", lwd = 0.8)
    }
    if (isTRUE(boxplots)) {
      b_lvls <- sort(unique(sf$bin_x))
      bw <- if (length(b_lvls) > 1L) 0.5 * min(diff(b_lvls)) else 0.5
      graphics::boxplot(split(sf$y, sf$bin_x), at = b_lvls, boxwex = bw,
                        add = TRUE, axes = FALSE, col = "#EAEAEA80",
                        outline = FALSE)
    }
    if (!is.null(df_q)) {
      sq <- df_q[df_q$facet_var == fv, , drop = FALSE]
      for (ql in levels(df_q$q_lab)) {
        sl <- sq[sq$q_lab == ql, , drop = FALSE]
        if (nrow(sl) > 0L) {
          sl <- sl[order(sl$bin_x), , drop = FALSE]
          j <- match(ql, levels(df_q$q_lab))
          graphics::lines(sl$bin_x, sl$value, col = sty$colour[j],
                          lwd = sty$lwd[j], lty = sty$linetype[j])
        }
      }
      graphics::legend("topleft", legend = levels(df_q$q_lab), col = sty$colour,
                       lwd = sty$lwd, lty = sty$linetype, bty = "n", cex = 0.8)
    }
  }
  invisible(df)
}

#' Parametric or Cluster Bootstrap for qrMixed Models
#'
#' Performs parametric bootstrap (simulating from the fitted Z-GH mixed model)
#' or nonparametric cluster bootstrap (resampling whole subjects with
#' replacement) for fixed effects, scale, shape, and covariance parameters
#' (inspired by \code{lqmm::boot.lqmm} and \code{lme4::bootMer}).
#'
#' @param object A fitted \code{"qrMixed"} object.
#' @param B Positive integer number of bootstrap replicates (default \code{100}).
#' @param type Resampling scheme: \code{"parametric"} or \code{"cluster"}.
#' @param level Nominal confidence level (default \code{0.95}).
#' @param seed Optional integer seed; restores \code{.Random.seed} on exit.
#' @param max.iter Optional SAEM iteration cap per bootstrap refit.
#' @param verbose Logical; display a text progress bar?
#' @return An object of class \code{"boot.qrMixed"}. Component \code{n.success}
#'   counts completed refits and \code{n.converged} those that met the tolerance.
#'   Refits use the \code{nu.grid} and \code{tol} of \code{object}.
#' @export
boot_qrMixed <- function(object, B = 100L,
                         type = c("parametric", "cluster"),
                         level = 0.95, seed = NULL,
                         max.iter = NULL, verbose = TRUE) {
  if (!inherits(object, "qrMixed")) {
    stop("'object' must be a fitted 'qrMixed' object.", call. = FALSE)
  }
  type <- match.arg(type)
  B <- as.integer(B)
  if (length(B) != 1L || is.na(B) || B < 2L) {
    stop("'B' must be an integer >= 2.", call. = FALSE)
  }
  if (!is.null(seed)) {
    if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      stats::runif(1)
    }
    R.seed <- get(".Random.seed", envir = .GlobalEnv)
    set.seed(seed)
    on.exit(assign(".Random.seed", R.seed, envir = .GlobalEnv), add = TRUE)
  }

  it_b <- if (is.null(max.iter)) object$max.iter else as.integer(max.iter)
  orig_vec <- c(object$beta, sigma = object$sigma,
                if (isTRUE(object$estimate.nu)) c(nu = object$nu))
  p_names <- names(orig_vec)
  reps <- matrix(NA_real_, nrow = B, ncol = length(orig_vec),
                 dimnames = list(NULL, p_names))
  conv <- rep(NA, B)

  if (type == "parametric") {
    sim_df <- simulate.qrMixed(object, nsim = B)
  } else {
    ids <- rownames(object$ranef)
    grp_chr <- as.character(object$groups)
    idx_by_subj <- lapply(ids, function(sid) which(grp_chr == sid))
    n_subj <- length(ids)
  }

  show_pb <- isTRUE(verbose) && B > 1L
  if (show_pb) {
    pb <- utils::txtProgressBar(min = 0L, max = B, style = 3L)
    on.exit(close(pb), add = TRUE)
  }

  for (b in seq_len(B)) {
    fit_b <- tryCatch({
      if (type == "parametric") {
        yb <- sim_df[[b]]
        if (object$model_type == "LMM") {
          qr_lmm.default(y = yb, x = object$X, z = object$Z,
                         groups = object$groups, p = object$p,
                         family = object$family, covariance = object$covariance,
                         nu = if (object$estimate.nu) NULL else object$nu,
                         estimate.nu = object$estimate.nu,
                         nu.grid = object$nu.grid, tol = object$tol,
                         max.iter = it_b, m = 10L, c = object$c,
                         M.IS = 50L, verbose = FALSE)
        } else {
          qr_nlmm.default(y = yb, x = object$x, groups = object$groups,
                          initial = unname(object$beta), exprNL = object$exprNL,
                          q = ncol(object$ranef), covar = object$covar,
                          p = object$p, family = object$family,
                          covariance = object$covariance,
                          nu = if (object$estimate.nu) NULL else object$nu,
                          estimate.nu = object$estimate.nu,
                          nu.grid = object$nu.grid, tol = object$tol,
                          max.iter = it_b, m = 10L, c = object$c,
                          M.IS = 50L, verbose = FALSE)
        }
      } else {
        pick <- sample.int(n_subj, size = n_subj, replace = TRUE)
        rows <- unlist(idx_by_subj[pick], use.names = FALSE)
        g_new <- rep(seq_len(n_subj), times = lengths(idx_by_subj[pick]))
        if (object$model_type == "LMM") {
          qr_lmm.default(y = object$y[rows],
                         x = object$X[rows, , drop = FALSE],
                         z = object$Z[rows, , drop = FALSE],
                         groups = g_new, p = object$p,
                         family = object$family, covariance = object$covariance,
                         nu = if (object$estimate.nu) NULL else object$nu,
                         estimate.nu = object$estimate.nu,
                         nu.grid = object$nu.grid, tol = object$tol,
                         max.iter = it_b, m = 10L, c = object$c,
                         M.IS = 50L, verbose = FALSE)
        } else {
          cov_b <- if (!is.null(object$covar)) {
            object$covar[rows, , drop = FALSE]
          } else {
            NULL
          }
          qr_nlmm.default(y = object$y[rows], x = object$x[rows],
                          groups = g_new, initial = unname(object$beta),
                          exprNL = object$exprNL, q = ncol(object$ranef),
                          covar = cov_b, p = object$p,
                          family = object$family, covariance = object$covariance,
                          nu = if (object$estimate.nu) NULL else object$nu,
                          estimate.nu = object$estimate.nu,
                          nu.grid = object$nu.grid, tol = object$tol,
                          max.iter = it_b, m = 10L, c = object$c,
                          M.IS = 50L, verbose = FALSE)
        }
      }
    }, error = function(e) NULL)

    if (!is.null(fit_b)) {
      reps[b, ] <- c(fit_b$beta, fit_b$sigma,
                     if (isTRUE(object$estimate.nu)) fit_b$nu)
      conv[b] <- isTRUE(fit_b$converged)
    }
    if (show_pb) utils::setTxtProgressBar(pb, b)
  }

  out <- list(
    original = orig_vec,
    replicates = reps,
    B = B,
    n.success = sum(stats::complete.cases(reps)),
    converged = conv,
    n.converged = sum(conv, na.rm = TRUE),
    type = type,
    level = level,
    model_type = object$model_type,
    family = object$family,
    covariance = object$covariance,
    p = object$p
  )
  class(out) <- "boot.qrMixed"
  out
}

# Completed refits and refits that met the tolerance are different counts
.cat_boot_counts <- function(x) {
  cat(sprintf("Replicates: %d of %d completed, %d converged\n",
              x$n.success, x$B, x$n.converged))
  if (x$n.converged < x$n.success) {
    cat("  (all completed replicates are used; the others reached max.iter)\n")
  }
}

#' @export
print.boot.qrMixed <- function(x, digits = 4L, ...) {
  cat(sprintf("Bootstrap qrMixed (%s, %s, %s, p = %.3f)\n",
              x$type, x$model_type, toupper(x$family), x$p))
  .cat_boot_counts(x)
  se_b <- apply(x$replicates, 2L, stats::sd, na.rm = TRUE)
  tab <- cbind(Estimate = x$original, "Boot SE" = se_b)
  print(round(tab, digits))
  invisible(x)
}

#' @export
summary.boot.qrMixed <- function(object, level = object$level, ...) {
  alpha <- 0.5 * (1.0 - level)
  est <- object$original
  mean_b <- apply(object$replicates, 2L, mean, na.rm = TRUE)
  se_b <- apply(object$replicates, 2L, stats::sd, na.rm = TRUE)
  lo <- apply(object$replicates, 2L, stats::quantile, probs = alpha,
              na.rm = TRUE, names = FALSE)
  hi <- apply(object$replicates, 2L, stats::quantile, probs = 1.0 - alpha,
              na.rm = TRUE, names = FALSE)
  zval <- est / se_b
  pval <- 2.0 * stats::pnorm(-abs(zval))
  tab <- cbind(Estimate = est, Bias = mean_b - est, "Boot SE" = se_b,
               "CI low" = lo, "CI high" = hi, "Pr(>|z|)" = pval)
  res <- list(table = tab, type = object$type, B = object$B,
              n.success = object$n.success,
              n.converged = object$n.converged, level = level,
              model_type = object$model_type, family = object$family,
              p = object$p)
  class(res) <- "summary.boot.qrMixed"
  res
}

#' @export
print.summary.boot.qrMixed <- function(x, digits = 4L, ...) {
  cat(sprintf("Bootstrap Summary (%s, %s, %s, p = %.3f, %.0f%% CI)\n",
              x$type, x$model_type, toupper(x$family), x$p, 100 * x$level))
  .cat_boot_counts(x)
  cat("\n")
  stats::printCoefmat(x$table, digits = digits, P.values = TRUE, has.Pvalue = TRUE)
  invisible(x)
}

#' @export
confint.boot.qrMixed <- function(object, parm, level = object$level,
                                 type = c("percentile", "normal"), ...) {
  type <- match.arg(type)
  nms <- names(object$original)
  if (missing(parm)) {
    idx <- seq_along(nms)
  } else if (is.character(parm)) {
    idx <- match(parm, nms)
  } else {
    idx <- parm
  }
  a <- 0.5 * (1.0 - level)
  pct <- sprintf("%.1f %%", 100 * c(a, 1.0 - a))
  if (type == "percentile") {
    lo <- apply(object$replicates[, idx, drop = FALSE], 2L,
                stats::quantile, probs = a, na.rm = TRUE, names = FALSE)
    hi <- apply(object$replicates[, idx, drop = FALSE], 2L,
                stats::quantile, probs = 1.0 - a, na.rm = TRUE, names = FALSE)
  } else {
    z_c <- stats::qnorm(1.0 - a)
    se_b <- apply(object$replicates[, idx, drop = FALSE], 2L,
                  stats::sd, na.rm = TRUE)
    lo <- object$original[idx] - z_c * se_b
    hi <- object$original[idx] + z_c * se_b
  }
  out <- cbind(lo, hi)
  rownames(out) <- nms[idx]
  colnames(out) <- pct
  out
}

# Line style of a set of sorted quantile levels. The median is solid and thick,
# the other levels are thin and dashed: blue below the median and red above it,
# darker for the levels farther from it. A single level is drawn as the median.
.quantile_style <- function(p, median = "#000000") {
  main <- abs(p - 0.5) < 1e-8 | length(p) == 1L
  list(colour = .quantile_colors(p, median),
       linewidth = ifelse(main, 0.85, 0.32),
       linetype = ifelse(main, "solid", "dashed"),
       lwd = ifelse(main, 2.0, 0.8))
}

.quantile_scales <- function(style) {
  list(ggplot2::scale_colour_manual(values = style$colour),
       ggplot2::scale_linewidth_manual(values = style$linewidth),
       ggplot2::scale_linetype_manual(values = style$linetype))
}

.quantile_colors <- function(p, median = "#000000") {
  out <- rep(median, length(p))
  lo <- which(p < 0.5 - 1e-8)
  hi <- which(p > 0.5 + 1e-8)
  lo <- lo[order(p[lo])]
  hi <- hi[order(-p[hi])]
  out[lo] <- grDevices::colorRampPalette(c("#1B4F72", "#85B5D6"))(length(lo))
  out[hi] <- grDevices::colorRampPalette(c("#C0392B", "#EBA79F"))(length(hi))
  out
}
