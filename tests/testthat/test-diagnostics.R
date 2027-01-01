test_that("PX-EM re-centering removes starting-value ridge on Soybean p=0.90", {
  skip_if_not_installed("qrNLMM")
  data("Soybean", package = "qrNLMM")
  cov_mat <- matrix(as.double(Soybean$Variety == "P"), ncol = 1L)
  ex <- nlmm_logistic(covar = TRUE)
  b1_vals <- numeric(3L)
  mb_vals <- numeric(3L)
  inits <- c(12, 17, 21)
  for (i in seq_along(inits)) {
    set.seed(123L + i)
    fit <- qr_nlmm(Soybean$weight, Soybean$Time, Soybean$Plot,
                   initial = c(inits[i], 55, 8.5, 3), exprNL = ex,
                   covar = cov_mat, p = 0.90, family = "ald",
                   max.iter = 350L, m = 15L, c = 0.5, M.IS = 400L,
                   verbose = FALSE)
    b1_vals[i] <- unname(fit$beta[1L])
    mb_vals[i] <- mean(fit$ranef[, 1L])
  }
  expect_lt(diff(range(b1_vals)), 0.6)
  expect_true(all(abs(mb_vals) < 0.35))
})

test_that("LMM high-level diagnostics and S3 methods work end-to-end", {
  set.seed(42L)
  n <- 25L; ni <- 5L; N <- n * ni
  id <- factor(rep(seq_len(n), each = ni))
  t_v <- rep(seq(-1, 1, length.out = ni), times = n)
  x1 <- rnorm(N)
  b0 <- rnorm(n, 0, 0.7)
  y <- 2.0 + 0.5 * x1 + b0[id] + rzgh(N, 0, 0.5, 0.5, "zvg", 2.5)
  df <- data.frame(y = y, x1 = x1, t = t_v, id = id)

  cmp <- compare_families(y ~ x1, random = ~ 1 + t | id, data = df,
                          p = 0.50, families = c("ald", "zvg"),
                          max.iter = 80L, m = 8L, M.IS = 200L)
  expect_s3_class(cmp, "qrMixed_compare")
  expect_equal(nrow(cmp$table), 2L)
  expect_true(is.finite(cmp$table$LRT_vs_ALD[cmp$table$Family == "ZVG"]))

  # Panels of the envelope plot: one row for two models, 2 x 2 for four
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    cmp4 <- cmp
    cmp4$fits <- stats::setNames(cmp$fits[c(1L, 2L, 1L, 2L)], c("a", "b", "c", "d"))
    shape <- function(...) {
      lay <- ggplot2::ggplot_build(plot(..., B = 20L, engine = "ggplot2"))$layout$layout
      c(max(lay$ROW), max(lay$COL))
    }
    expect_equal(shape(cmp), c(1L, 2L))
    expect_equal(shape(cmp4), c(2L, 2L))
    expect_equal(shape(cmp4, ncol = 4L), c(1L, 4L))
  }

  fit <- cmp$fits$zvg
  ci <- confint(fit)
  expect_equal(dim(ci), c(2L, 2L))
  expect_equal(sigma(fit), fit$sigma)
  vc <- VarCorr(fit)
  expect_equal(dim(vc$Psi), c(2L, 2L))

  inf <- influence_subjects(fit)
  expect_equal(nrow(inf), n)
  expect_true(all(c("id", "avg_weight", "mahalanobis", "flag") %in% names(inf)))

  mq <- marginal_quantiles(fit, probs = c(0.10, 0.50, 0.90), B = 200L)
  expect_equal(nrow(mq), N)
  expect_true(all(mq$q0.10 <= mq$q0.50 & mq$q0.50 <= mq$q0.90))

  cc <- compare_covariances(fit, structures = c("pdSymm", "pdDiag"))
  expect_s3_class(cc, "qrMixed_compare")
  expect_equal(nrow(cc$table), 2L)

  flist <- qr_lmm(y ~ x1, random = ~ 1 + t | id, data = df,
                  p = c(0.25, 0.50, 0.75), family = "zvg",
                  max.iter = 80L, m = 8L, M.IS = 200L, verbose = FALSE)
  expect_s3_class(summary(flist), "summary.qrMixed_list")
  expect_length(logLik(flist), 3L)
  expect_length(AIC(flist), 3L)
  expect_length(BIC(flist), 3L)
  expect_length(confint(flist), 3L)
  cr <- check_crossing(flist)
  expect_true(is.logical(cr$has_crossing))
  env_l <- envelope(flist, B = 30L)
  expect_equal(nrow(env_l), 3L * N)
})

test_that("NLMM templates, x_var formula arg, and plot_zgh work cleanly", {
  expect_true(is.expression(nlmm_logistic()))
  expect_true(is.expression(nlmm_logistic(covar = TRUE)))
  expect_true(is.expression(nlmm_biexp()))
  expect_true(is.expression(nlmm_asymp()))

  out_b <- plot_zgh(p = c(0.10, 0.50, 0.90), type = "density", engine = "base")
  expect_true(is.data.frame(out_b))

  if (requireNamespace("ggplot2", quietly = TRUE)) {
    out_g <- plot_zgh(p = c(0.10, 0.50), type = "influence", engine = "ggplot2")
    expect_s3_class(out_g, "ggplot")
  }
})

test_that("Conditional PX-EM handles partially paired correlated LMM (Cholesterol)", {
  skip_if_not_installed("qrLMM")
  data("Cholesterol", package = "qrLMM")
  dc <- Cholesterol
  dc$y <- dc$cholst / 100.0
  dc$t_s <- (dc$year - 5.0) / 10.0
  set.seed(150L)
  fit_zvg <- qr_lmm(y ~ sex + age, random = ~ 1 + t_s | newid, data = dc,
                    p = 0.50, family = "zvg", max.iter = 400L, m = 15L,
                    c = 0.5, M.IS = 2000L, verbose = FALSE)
  expect_true(fit_zvg$loglik > -197.5)
  expect_lt(abs(unname(fit_zvg$beta[1L]) - 1.54), 0.12)
})

test_that("history$alpha, K1, nlmm_logistic(q=3), and subject_curves work", {
  expect_true(is.expression(nlmm_logistic(covar = TRUE, q = 3L)))
  expect_true(is.expression(nlmm_logistic(covar = FALSE, q = 3L)))

  set.seed(7L)
  n <- 18L; ni <- 5L; N <- n * ni
  id <- factor(rep(seq_len(n), each = ni))
  t_v <- rep(seq(-1, 1, length.out = ni), times = n)
  x1 <- rnorm(N)
  y <- 1.5 + 0.6 * x1 + rnorm(n, 0, 0.5)[id] + rzgh(N, 0, 0.4, 0.5, "zvg", 2.5)
  df <- data.frame(y = y, x1 = x1, t = t_v, id = id)
  flist <- qr_lmm(y ~ x1, random = ~ 1 + t | id, data = df,
                  p = c(0.10, 0.50, 0.90), family = "zvg",
                  max.iter = 50L, m = 6L, c = 0.5, M.IS = 150L, verbose = FALSE)
  expect_equal(ncol(flist[[1L]]$history$alpha), 3L)
  expect_equal(flist[[1L]]$history$K1, 25L)

  sc_all <- subject_curves(flist, n.subjects = 3L)
  expect_s3_class(sc_all, "qrMixed_subjects")
  expect_equal(length(sc_all$ids), 3L)

  sc_id <- subject_curves(flist, ids = c("1", "5"))
  expect_equal(sc_id$ids, c("1", "5"))

  if (requireNamespace("ggplot2", quietly = TRUE)) {
    g_conv <- plot(flist[[2L]], type = "convergence", engine = "ggplot2")
    expect_s3_class(g_conv, "ggplot")
    g_conv2 <- plot_convergence(flist, p = 0.90, engine = "ggplot2")
    expect_s3_class(g_conv2, "ggplot")
    g_conv3 <- plot_convergence(flist, engine = "ggplot2")
    expect_s3_class(g_conv3, "ggplot")
    g_sub <- plot(flist, type = "subjects", ids = c("1", "2", "3"), engine = "ggplot2")
    expect_s3_class(g_sub, "ggplot")
  }
  expect_error(plot_convergence(flist, p = 0.33), "not found")
  expect_error(plot_convergence(list()), "qrMixed")
})
