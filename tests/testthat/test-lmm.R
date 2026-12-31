test_that("qr_lmm supports all 4 covariance structures, formulas, multi-p, and S3 UX", {
  set.seed(42)
  n <- 40; ni <- 5; N <- n * ni
  g <- rep(seq_len(n), each = ni)
  x1 <- rnorm(N)
  t_s <- rep(seq(-1, 1, length.out = ni), n)
  b0 <- rnorm(n, 0, 0.5)
  b1 <- rnorm(n, 0, 0.35)
  y <- 1.5 - 0.8 * x1 + b0[g] + b1[g] * t_s + rzgh(N, sigma = 0.5, p = 0.25, family = "zvg", nu = 2.5)
  dat <- data.frame(y = y, x1 = x1, t_s = t_s, id = g)

  fits <- list()
  for (cs in c("pdSymm", "pdDiag", "pdIdent", "pdCompSymm")) {
    f <- qr_lmm(y ~ x1, random = ~ 1 + t_s | id, data = dat,
                p = 0.25, family = "zvg", covariance = cs,
                max.iter = 120, m = 8, M.IS = 400)
    expect_s3_class(f, "qrMixed")
    expect_true(all(is.finite(coef(f))))
    expect_true(is.finite(as.numeric(logLik(f))))
    expect_equal(nobs(f), N)
    fits[[cs]] <- f
  }
  expect_equal(fits$pdDiag$Psi[1, 2], 0.0)
  expect_equal(fits$pdIdent$Psi[1, 1], fits$pdIdent$Psi[2, 2], tolerance = 1e-12)
  expect_equal(fits$pdIdent$Psi[1, 2], 0.0)
  expect_equal(fits$pdCompSymm$Psi[1, 1], fits$pdCompSymm$Psi[2, 2], tolerance = 1e-12)

  # anova LRT table & S3 methods
  f_ald <- qr_lmm(y ~ x1, random = ~ 1 + t_s | id, data = dat,
                  p = 0.25, family = "ald", covariance = "pdSymm",
                  max.iter = 120, m = 8, M.IS = 400)
  tab <- anova(f_ald, fits$pdSymm)
  expect_equal(nrow(tab), 2L)
  expect_true(all(is.finite(tab$AIC)))
  expect_equal(dim(ranef(fits$pdSymm)), c(n, 2L))
  expect_equal(length(residuals(fits$pdSymm, type = "quantile")), N)
  expect_equal(length(predict(fits$pdSymm, newdata = dat[1:10, ], level = "population")), 10L)
  expect_equal(length(predict(fits$pdSymm, newdata = dat[1:10, ], level = "subject")), 10L)
  env <- envelope(fits$pdSymm, B = 20)
  expect_equal(nrow(env), N)
  expect_silent(capture.output(print(summary(fits$pdSymm))))

  # Multi-quantile list preserves length == length(p)
  ml <- qr_lmm(y ~ x1, random = ~ 1 + t_s | id, data = dat,
               p = c(0.25, 0.75), family = "znig",
               max.iter = 80, m = 6, M.IS = 200, verbose = FALSE)
  expect_s3_class(ml, "qrMixed_list")
  expect_equal(length(ml), 2L)
  expect_equal(dim(coef(ml)), c(2L, 2L))
})
