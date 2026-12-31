# Complete S3 modeling methods and diagnostics for qrMixed & qrMixed_list

#' Extract Random Effects
#'
#' @param object A fitted model object.
#' @param ... Additional arguments passed to methods.
#' @return A matrix of conditional mean random effects.
#' @export
ranef <- function(object, ...) {
  UseMethod("ranef")
}

#' @export
ranef.qrMixed <- function(object, ...) {
  object$ranef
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
  cat(sprintf("Subjects = %d; Observations = %d; Iterations = %d (%s)\n",
              x$n, x$N, x$n.iter, if (x$converged) "converged" else "max.iter"))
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
    Psi = object$Psi,
    loglik = object$loglik,
    aic = object$aic,
    bic = object$bic,
    npar = object$npar,
    n.iter = object$n.iter,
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
  print(round(x$coef, digits))
  cat(sprintf("\nScale: sigma = %.4f (SE = %.4f)\n", x$sigma, x$se.sigma))
  if (x$estimate.nu) {
    cat(sprintf("Shape: nu    = %.4f (SE = %.4f)\n", x$nu, x$se.nu))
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
  cat(sprintf("Iterations = %d (%s) | Accept = %.3f | Time = %.2fs\n",
              x$n.iter, if (x$converged) "converged" else "max.iter",
              x$accept.rate, x$elapsed))
  invisible(x)
}

#' @export
coef.qrMixed <- function(object, ...) {
  object$beta
}

#' @export
vcov.qrMixed <- function(object, ...) {
  object$vcov
}

#' @export
fitted.qrMixed <- function(object, ...) {
  object$fitted.values
}

#' @export
residuals.qrMixed <- function(object, type = c("raw", "quantile"), ...) {
  type <- match.arg(type)
  if (type == "raw") return(object$residuals)
  u <- pzgh(object$y, mu = object$fitted.values, sigma = object$sigma,
            p = object$p, family = object$family, nu = object$nu)
  u <- pmin(pmax(u, 1e-12), 1.0 - 1e-12)
  stats::qnorm(u)
}

#' @export
predict.qrMixed <- function(object, newdata = NULL,
                            level = c("subject", "population"), ...) {
  level <- match.arg(level)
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
  # NLMM population prediction
  x_new <- as.double(newdata[["x"]])
  cov_new <- if (object$nc > 0L) as.double(as.matrix(newdata[, colnames(object$covar), drop = FALSE])) else numeric(0L)
  as.numeric(.Call(C_qrmixed_eval_bc, x_new, object$beta, rep(0.0, ncol(object$ranef)),
                   cov_new, as.integer(object$nc),
                   object$bc$ops, object$bc$args, object$bc$consts))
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
#' @param ... Additional arguments passed to methods.
#' @return A list containing the covariance matrix \code{Psi}, standard
#'   deviations \code{sd}, correlation matrix \code{cor}, and structure name.
#' @export
VarCorr <- function(x, ...) {
  UseMethod("VarCorr")
}

#' @export
VarCorr.qrMixed <- function(x, ...) {
  Psi <- x$Psi
  sds <- sqrt(pmax(diag(Psi), 0.0))
  cor_mat <- if (length(sds) > 1L && all(sds > 0)) stats::cov2cor(Psi) else matrix(1.0, 1L, 1L)
  dimnames(cor_mat) <- dimnames(Psi)
  list(Psi = Psi, sd = sds, cor = cor_mat, structure = x$covariance)
}

#' @export
plot.qrMixed <- function(x, type = c("convergence", "weights", "envelope",
                                     "residuals", "qq_ranef", "curves"),
                         label.id = TRUE,
                         engine = c("auto", "base", "ggplot2"), ...) {
  type <- match.arg(type)
  engine <- .resolve_plot_engine(engine)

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
    op <- graphics::par(mfrow = c(1L, q), mar = c(4.0, 3.8, 2.5, 0.8))
    on.exit(graphics::par(op), add = TRUE)
    for (r in seq_len(q)) {
      stats::qqnorm(x$ranef[, r], pch = 19, cex = 0.8, col = "#1F77B4",
                    main = sprintf("Normal Q-Q: %s", colnames(x$ranef)[r]))
      stats::qqline(x$ranef[, r], col = "#D62728", lwd = 1.4, lty = 2)
    }
    return(invisible(x$ranef))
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
    if (engine == "ggplot2") {
      g <- ggplot2::ggplot() +
        ggplot2::geom_line(data = df_obs, ggplot2::aes(x = Time, y = y, group = grp),
                           colour = "grey80", linewidth = 0.35) +
        ggplot2::geom_line(data = df_c, ggplot2::aes(x = Time, y = value, colour = p_lab),
                           linewidth = 0.88) +
        ggplot2::labs(x = "x", y = "y", colour = NULL) +
        .theme_qrmixed_gg()
      print(g)
      return(invisible(g))
    }
    graphics::plot(df_obs$Time, df_obs$y, pch = 19, cex = 0.55, col = "grey75",
                   xlab = "x", ylab = "y")
    cols <- grDevices::palette.colors(length(levels(df_c$p_lab)), palette = "Okabe-Ito")
    for (j in seq_along(levels(df_c$p_lab))) {
      sub <- df_c[df_c$p_lab == levels(df_c$p_lab)[j], , drop = FALSE]
      graphics::lines(sub$Time, sub$value, col = cols[j], lwd = 2.0)
    }
    graphics::legend("topleft", legend = levels(df_c$p_lab), col = cols, lwd = 2.0, bty = "n")
    return(invisible(df_c))
  }

  # type == "profiles"
  cf <- coef.qrMixed_list(x)
  se <- do.call(rbind, lapply(x, function(f) f$se.beta))
  k <- ncol(cf)
  if (engine == "ggplot2") {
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
    graphics::plot(p_vec, cf[, j], type = "b", pch = 19, ylim = range(c(lo, hi)),
                   xlab = "Quantile p", ylab = colnames(cf)[j], main = colnames(cf)[j])
    graphics::polygon(c(p_vec, rev(p_vec)), c(lo, rev(hi)), col = "#1F77B428", border = NA)
    graphics::lines(p_vec, cf[, j], type = "b", pch = 19)
  }
  invisible(x)
}
