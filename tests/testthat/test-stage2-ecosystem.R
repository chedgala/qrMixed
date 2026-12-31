test_that("qzgh() accurately inverts pzgh() across all 6 Z-GH families", {
  fams <- list(
    list(fam = "ald",      nu = 1.0),
    list(fam = "zvg",      nu = 2.5),
    list(fam = "zghst",    nu = 4.0),
    list(fam = "znig",     nu = 1.5),
    list(fam = "zhd",      nu = 1.5),
    list(fam = "zgh_half", nu = 1.5)
  )
  probs <- c(0.05, 0.25, 0.50, 0.85, 0.95)
  for (fn in fams) {
    for (p in c(0.25, 0.50, 0.80)) {
      qs <- qzgh(probs, mu = 1.2, sigma = 0.7, p = p, family = fn$fam, nu = fn$nu)
      ps_back <- pzgh(qs, mu = 1.2, sigma = 0.7, p = p, family = fn$fam, nu = fn$nu)
      expect_equal(ps_back, probs, tolerance = 1e-6)
      # Exact zero-quantile anchor
      expect_equal(qzgh(p, mu = 2.5, sigma = 1.3, p = p, family = fn$fam, nu = fn$nu),
                   2.5, tolerance = 1e-12)
    }
  }
  # lower.tail, log.p, boundaries, NaNs, recycling
  u <- 0.3
  q1 <- qzgh(u, p = 0.5, family = "ald")
  expect_equal(qzgh(1 - u, p = 0.5, family = "ald", lower.tail = FALSE), q1, tolerance = 1e-12)
  expect_equal(qzgh(log(u), p = 0.5, family = "ald", log.p = TRUE), q1, tolerance = 1e-12)
  expect_equal(qzgh(c(0, 1), p = 0.5, family = "zvg"), c(-Inf, Inf))
  expect_warning(bad <- qzgh(c(-0.1, 1.2), p = 0.5, family = "ald"), "NaNs")
  expect_true(all(is.nan(bad)))
  expect_length(qzgh(c(0.2, 0.8), mu = c(0, 1, 2, 3), p = 0.5, family = "ald"), 4L)
})

test_that("Block A/B/C ecosystem methods work end-to-end for LMM and NLMM", {
  set.seed(2026)
  n <- 18; ni <- 5; N <- n * ni
  id <- factor(rep(seq_len(n), each = ni))
  t_s <- rep(seq(-1, 1, length.out = ni), times = n)
  grp_f <- rep(rep(c("A", "B"), length.out = n), each = ni)
  x1 <- rnorm(N)
  b0 <- rnorm(n, 0, 0.5)
  b1 <- rnorm(n, 0, 0.25)
  y <- 1.5 + 0.8 * x1 + b0[id] + b1[id] * t_s +
    rzgh(N, sigma = 0.35, p = 0.5, family = "zvg", nu = 2.5)
  dat <- data.frame(y = y, x1 = x1, t_s = t_s, id = id, grp_f = grp_f)

  fit <- qr_lmm(y ~ x1 + t_s, random = ~ 1 + t_s | id, data = dat,
                p = 0.5, family = "zvg", covariance = "pdSymm",
                max.iter = 35, m = 4, M.IS = 120)

  # level = 0 / 1 parity
  expect_equal(predict(fit, level = 0), predict(fit, level = "population"))
  expect_equal(predict(fit, level = 1), predict(fit, level = "subject"))
  expect_equal(fitted(fit, level = 0), predict(fit, level = "population"))
  expect_equal(fitted(fit, level = 1), predict(fit, level = "subject"))
  expect_equal(residuals(fit, type = "pearson", level = 1),
               (fit$y - fitted(fit, level = 1)) / fit$sigma)
  expect_equal(residuals(fit, type = "raw", level = 0),
               fit$y - fitted(fit, level = 0))
  expect_equal(length(residuals(fit, type = "quantile", level = 0)), N)

  c0 <- coef(fit, level = 0)
  c1 <- coef(fit, level = 1)
  expect_equal(c0, fit$beta)
  expect_true(is.data.frame(c1))
  expect_equal(dim(c1), c(n, length(fit$beta)))

  # ranef condVar & augFrame
  re_cv <- ranef(fit, condVar = TRUE)
  pv <- attr(re_cv, "postVar")
  expect_equal(dim(pv), c(2L, 2L, n))
  re_aug <- ranef(fit, augFrame = TRUE, condVar = TRUE, data = dat)
  expect_true(is.data.frame(re_aug))
  expect_true("grp_f" %in% names(re_aug))
  expect_false(is.null(attr(re_aug, "postVar")))

  # predint analytical
  pi_df <- predint(fit, level = 0.95)
  expect_s3_class(pi_df, "predint.qrMixed")
  expect_equal(nrow(pi_df), 2L * n)
  expect_true(all(pi_df$se > 0))
  expect_true(all(pi_df$lower < pi_df$estimate & pi_df$estimate < pi_df$upper))
  expect_silent(capture.output(print(pi_df)))

  # intervals, VarCorr print, isSingular, ngrps, getVarCov
  iv <- intervals(fit, level = 0.95)
  expect_s3_class(iv, "intervals.qrMixed")
  expect_true(all(iv$scale[, "lower"] > 0, na.rm = TRUE))
  expect_true(all(iv$var_cov[c("Psi[1,1]", "Psi[2,2]"), "lower"] > 0))
  expect_silent(capture.output(print(iv)))

  vc <- VarCorr(fit)
  expect_s3_class(vc, "VarCorr.qrMixed")
  vc_txt <- capture.output(print(vc))
  expect_true(any(grepl("Std.Dev.", vc_txt)))

  expect_false(isSingular(fit))
  fit_sing <- fit
  fit_sing$Psi <- diag(c(1e-10, 1e-10))
  expect_true(isSingular(fit_sing))

  ng <- ngrps(fit)
  expect_equal(unname(ng), n)

  expect_equal(getVarCov(fit, type = "random.effects"), fit$Psi,
               ignore_attr = "group.levels")
  gc_c <- getVarCov(fit, individuals = 1L, type = "conditional")
  gc_m <- getVarCov(fit, individuals = 1:2, type = "marginal")
  expect_equal(dim(gc_c), c(ni, ni))
  expect_length(gc_m, 2L)

  # Dynamic nlme / lme4 dispatch for Stage 2 generics
  if (requireNamespace("nlme", quietly = TRUE)) {
    expect_equal(nlme::ACF(fit, maxLag = 3), ACF(fit, maxLag = 3))
    expect_equal(nlme::intervals(fit), intervals(fit))
    expect_equal(nlme::getVarCov(fit), getVarCov(fit))
  }
  if (requireNamespace("lme4", quietly = TRUE)) {
    expect_equal(lme4::ngrps(fit), ngrps(fit))
  }

  # ACF & graphics (base + ggplot2)
  acf_df <- ACF(fit, maxLag = 3)
  expect_s3_class(acf_df, "ACF.qrMixed")
  expect_equal(acf_df$ACF[1L], 1.0)
  expect_silent(capture.output(print(acf_df)))
  expect_silent(plot(acf_df, engine = "base"))
  expect_silent(plot_ranef(fit, engine = "base"))
  expect_silent(plot(fit, type = "qq_ranef", label.id = TRUE, engine = "base"))
  expect_silent(plot_profiles(dat, y ~ t_s | id, facet = "grp_f",
                              boxplots = TRUE, engine = "base"))

  if (requireNamespace("ggplot2", quietly = TRUE)) {
    expect_s3_class(plot(acf_df, engine = "ggplot2"), "ggplot")
    expect_s3_class(plot(fit, type = "ranef", engine = "ggplot2"), "ggplot")
    expect_s3_class(plot(fit, type = "qq_ranef", label.id = TRUE,
                         engine = "ggplot2"), "ggplot")
    expect_s3_class(plot_profiles(dat, y ~ t_s | id, facet = "grp_f",
                                  boxplots = TRUE, engine = "ggplot2"), "ggplot")
    flist <- qr_lmm(y ~ x1 + t_s, random = ~ 1 + t_s | id, data = dat,
                    p = c(0.25, 0.50, 0.75), max.iter = 20, m = 3, M.IS = 80,
                    verbose = FALSE)
    expect_length(isSingular(flist), 3L)
    expect_equal(unname(ngrps(flist)), n)
    sc <- subject_curves(flist, n.subjects = 2L)
    expect_s3_class(plot(sc, engine = "ggplot2"), "ggplot")
    expect_silent(plot(sc, engine = "base"))
  }

  # boot_qrMixed (parametric & cluster)
  bt_p <- boot_qrMixed(fit, B = 3L, type = "parametric", seed = 5,
                       max.iter = 12L, verbose = FALSE)
  expect_s3_class(bt_p, "boot.qrMixed")
  expect_equal(bt_p$n.success, 3L)
  expect_silent(capture.output(print(bt_p)))
  expect_silent(capture.output(print(summary(bt_p))))
  expect_equal(dim(confint(bt_p, type = "percentile")), c(length(bt_p$original), 2L))
  expect_equal(dim(confint(bt_p, type = "normal")), c(length(bt_p$original), 2L))

  bt_c <- boot_qrMixed(fit, B = 3L, type = "cluster", seed = 6,
                       max.iter = 12L, verbose = FALSE)
  expect_equal(bt_c$n.success, 3L)

  # NLMM subject-level predict(newdata, level = 1) & predint
  t_nl <- rep(seq(0.5, 3.0, length.out = ni), times = n)
  y_nl <- (4 + b0[id]) * exp(-0.4 * t_nl) + rzgh(N, sigma = 0.2, p = 0.5, family = "zvg")
  d_nl <- data.frame(y = y_nl, x = t_nl, id = id)
  fnl <- qr_nlmm(y ~ (fixed[1] + random[1]) * exp(-fixed[2] * x),
                 data = d_nl, groups = "id", initial = c(4, 0.4),
                 max.iter = 20, m = 4, M.IS = 100)
  p0 <- predict(fnl, newdata = d_nl[1:10, ], level = 0)
  p1 <- predict(fnl, newdata = d_nl[1:10, ], level = 1)
  expect_false(all(abs(p1 - p0) < 1e-8))
  expect_equal(unname(ngrps(fnl)), n)
  expect_equal(nrow(predint(fnl)), n)
})
