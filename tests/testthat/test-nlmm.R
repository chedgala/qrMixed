test_that("qr_nlmm collapses to qr_lmm on linear model with accept rate 1.0", {
  set.seed(101)
  n <- 35; ni <- 5; N <- n * ni
  g <- rep(seq_len(n), each = ni)
  x1 <- rnorm(N)
  t_s <- rep(seq(-1, 1, length.out = ni), n)
  b0 <- rnorm(n, 0, 0.5)
  b1 <- rnorm(n, 0, 0.3)
  y <- 1.5 - 0.8 * x1 + b0[g] + b1[g] * t_s + rzgh(N, sigma = 0.5, p = 0.25, family = "zvg", nu = 2.5)

  f_lmm <- qr_lmm(y, x = cbind(1, x1), z = cbind(1, t_s), groups = g,
                  p = 0.25, family = "zvg", nu = 2.5, estimate.nu = FALSE,
                  max.iter = 160, m = 10, n.chains = 1, M.IS = 600)
  expr <- expression(fixed[1] + fixed[2] * covar[1] + random[1] + random[2] * x)
  f_nlmm <- qr_nlmm(y, x = t_s, covar = cbind(x1), groups = g,
                    initial = c(1.0, -0.5), exprNL = expr,
                    p = 0.25, family = "zvg", nu = 2.5, estimate.nu = FALSE,
                    max.iter = 160, m = 10, M.IS = 600)
  expect_gt(f_nlmm$accept.rate, 0.999)
  expect_lt(max(abs(coef(f_lmm) - coef(f_nlmm))), 0.05)
  expect_lt(abs(f_lmm$sigma - f_nlmm$sigma), 0.04)
  expect_lt(abs(as.numeric(logLik(f_lmm)) - as.numeric(logLik(f_nlmm))), 1.5)
})

test_that("qr_nlmm fits logistic growth model with high MH acceptance", {
  set.seed(202)
  n <- 30; ni <- 6; N <- n * ni
  g <- rep(seq_len(n), each = ni)
  t_s <- rep(seq(15, 85, length.out = ni), n)
  b1 <- rnorm(n, 0, 1.5)
  b2 <- rnorm(n, 0, 2.0)
  y <- (20 + b1[g]) / (1 + exp(-(t_s - (50 + b2[g])) / 8)) +
    rzgh(N, sigma = 0.5, p = 0.5, family = "zvg", nu = 2.5)
  expr <- expression((fixed[1] + random[1]) / (1 + exp(-(x - (fixed[2] + random[2])) / fixed[3])))
  fit <- qr_nlmm(y, x = t_s, groups = g, initial = c(19, 51, 8.2), exprNL = expr,
                 p = 0.5, family = "zvg", max.iter = 160, m = 10, M.IS = 500)
  expect_s3_class(fit, "qrMixed")
  expect_gt(fit$accept.rate, 0.90)
  expect_lt(max(abs(coef(fit) - c(20, 50, 8)) / c(20, 50, 8)), 0.08)
  expect_equal(length(predict(fit, level = "population")), N)
})
