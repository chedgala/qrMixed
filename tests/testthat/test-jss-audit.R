test_that("Cholesterol baseline numerical invariance holds to machine precision", {
  skip_if_not_installed("qrLMM")
  skip_on_cran()
  data("Cholesterol", package = "qrLMM")
  d <- Cholesterol
  d$y <- d$cholst / 100
  d$time <- (d$year - 5) / 10
  set.seed(1)
  fit <- qr_lmm(y ~ sex + age, random = ~ 1 + time | newid, data = d,
                p = 0.5, family = "zvg", covariance = "pdCompSymm",
                max.iter = 350, c = 0.5)
  expect_equal(
    unname(coef(fit)),
    c(1.5194173632752279, -0.056363482093101151, 0.018297611684352809),
    tolerance = 1e-12
  )
  expect_equal(as.numeric(logLik(fit)), -196.48737380710816, tolerance = 1e-12)
  expect_false(fit$converged)
  expect_equal(fit$n.iter, 350L)
  expect_equal(fit$max.iter, 350L)
  expect_equal(fit$tol, 1e-4)
  expect_true(is.finite(fit$max.rel.change))
  expect_true(is.finite(fit$max.se.change))
})

test_that("qr_lmm() and qr_nlmm() share the documented iteration defaults", {
  for (f in list(qrMixed:::qr_lmm.default, qrMixed:::qr_lmm.formula,
                 qrMixed:::qr_nlmm.default, qrMixed:::qr_nlmm.formula)) {
    expect_equal(formals(f)$max.iter, 2000L)
    expect_equal(formals(f)$c, 0.2)
  }
})

test_that("update() works for formula, default, NLMM, and multi-quantile fits", {
  set.seed(10)
  n <- 15; ni <- 4; N <- n * ni
  g <- rep(seq_len(n), each = ni)
  x1 <- rnorm(N)
  t_s <- rep(seq(-1, 1, length.out = ni), n)
  b <- rnorm(n, 0, 0.3)
  y <- 2 + 1.0 * x1 + b[g] + rzgh(N, sigma = 0.3, p = 0.5, family = "zvg", nu = 2.5)
  dat <- data.frame(y = y, x1 = x1, t_s = t_s, id = g)

  fit <- qr_lmm(y ~ x1 + t_s, random = ~ 1 | id, data = dat, p = 0.5,
                family = "zvg", max.iter = 25, m = 4, M.IS = 100)
  fit_p25 <- update(fit, p = 0.25)
  expect_s3_class(fit_p25, "qrMixed")
  expect_equal(fit_p25$p, 0.25)

  fit_sub <- update(fit, . ~ x1)
  expect_s3_class(fit_sub, "qrMixed")
  expect_equal(names(coef(fit_sub)), c("(Intercept)", "x1"))

  fit_mq <- qr_lmm(y ~ x1, random = ~ 1 | id, data = dat,
                   p = c(0.25, 0.75), family = "zvg",
                   max.iter = 20, m = 4, M.IS = 100, verbose = FALSE)
  fit_mq2 <- update(fit_mq, p = c(0.3, 0.5))
  expect_s3_class(fit_mq2, "qrMixed_list")
  expect_equal(attr(fit_mq2, "p"), c(0.3, 0.5))

  t_nl <- rep(seq(0.5, 3, length.out = ni), n)
  y_nl <- (4 + b[g]) * exp(-0.4 * t_nl) + rzgh(N, sigma = 0.2, p = 0.5, family = "zvg", nu = 2.5)
  dat_nl <- data.frame(y = y_nl, x = t_nl, id = g)
  fnl <- qr_nlmm(y ~ (fixed[1] + random[1]) * exp(-fixed[2] * x),
                 data = dat_nl, groups = "id", initial = c(4, 0.4),
                 p = 0.5, family = "zvg", max.iter = 20, m = 4, M.IS = 100)
  fnl25 <- update(fnl, p = 0.25)
  expect_s3_class(fnl25, "qrMixed")
  expect_equal(fnl25$p, 0.25)
})

test_that("unknown arguments raise an error in qr_lmm and qr_nlmm", {
  set.seed(11)
  n <- 10; ni <- 4; N <- n * ni
  g <- rep(seq_len(n), each = ni)
  x1 <- rnorm(N)
  y <- 1 + x1 + rnorm(N, 0, 0.3)
  dat <- data.frame(y = y, x = seq(0.5, 2, length.out = N), x1 = x1, id = g)

  expect_error(
    qr_lmm(y ~ x1, random = ~ 1 | id, data = dat, max.iter = 15, m = 3, M.IS = 80, bogus = 3),
    "bogus"
  )
  expect_error(
    qr_lmm(y, cbind(1, x1), cbind(rep(1, N)), g, max.iter = 15, m = 3, M.IS = 80, bogus = 3),
    "bogus"
  )
  expr <- expression((fixed[1] + random[1]) * exp(-fixed[2] * x))
  expect_error(
    qr_nlmm(y ~ (fixed[1] + random[1]) * exp(-fixed[2] * x),
            data = dat, groups = "id", initial = c(2, 0.3),
            max.iter = 15, m = 3, M.IS = 80, bogus = 3),
    "bogus"
  )
  expect_error(
    qr_nlmm(y, x = dat$x, groups = g, initial = c(2, 0.3), exprNL = expr,
            max.iter = 15, m = 3, M.IS = 80, bogus = 3),
    "bogus"
  )
})

test_that("nlme::ranef, nlme::VarCorr, and nlme::fixef dispatch cleanly", {
  skip_if_not_installed("nlme")
  set.seed(12)
  n <- 12; ni <- 4; N <- n * ni
  g <- rep(seq_len(n), each = ni)
  x1 <- rnorm(N)
  y <- 1 + 0.5 * x1 + rnorm(N, 0, 0.3)
  dat <- data.frame(y = y, x1 = x1, id = g)
  fit <- qr_lmm(y ~ x1, random = ~ 1 | id, data = dat,
                max.iter = 20, m = 4, M.IS = 100)
  expect_equal(nlme::ranef(fit), qrMixed::ranef(fit))
  expect_equal(nlme::VarCorr(fit), qrMixed::VarCorr(fit))
  expect_equal(nlme::fixef(fit), qrMixed::fixef(fit))
})

test_that("fixef(), terms(), formula(), and simulate() work for LMM and NLMM", {
  set.seed(13)
  n <- 15; ni <- 4; N <- n * ni
  g <- rep(seq_len(n), each = ni)
  x1 <- rnorm(N)
  t_s <- rep(seq(-1, 1, length.out = ni), n)
  b <- rnorm(n, 0, 0.3)
  y <- 1 + 0.5 * x1 + b[g] + rzgh(N, sigma = 0.3, p = 0.5, family = "zvg", nu = 2.5)
  dat <- data.frame(y = y, x1 = x1, t_s = t_s, id = g)

  fit <- qr_lmm(y ~ x1 + t_s, random = ~ 1 + t_s | id, data = dat,
                max.iter = 20, m = 4, M.IS = 100)
  expect_equal(fixef(fit), coef(fit))
  expect_s3_class(terms(fit), "terms")
  expect_s3_class(terms(fit, type = "random"), "terms")
  expect_equal(formula(fit), y ~ x1 + t_s)
  expect_equal(formula(fit, type = "random"), ~ 1 + t_s)

  fit_mq <- qr_lmm(y ~ x1, random = ~ 1 | id, data = dat,
                   p = c(0.25, 0.75), max.iter = 15, m = 3, M.IS = 80, verbose = FALSE)
  expect_equal(fixef(fit_mq), coef(fit_mq))

  old_seed <- .Random.seed
  s1 <- simulate(fit, nsim = 3, seed = 42)
  expect_identical(.Random.seed, old_seed)
  s2 <- simulate(fit, nsim = 3, seed = 42)
  expect_equal(s1, s2)
  expect_equal(dim(s1), c(N, 3L))
  expect_equal(colnames(s1), c("sim_1", "sim_2", "sim_3"))
  expect_false(is.null(attr(s1, "seed")))

  t_nl <- rep(seq(0.5, 3, length.out = ni), n)
  y_nl <- (4 + b[g]) * exp(-0.4 * t_nl) + rzgh(N, sigma = 0.2, p = 0.5, family = "zvg", nu = 2.5)
  fnl <- qr_nlmm(y_nl, x = t_nl, groups = g, initial = c(4, 0.4),
                 exprNL = expression((fixed[1] + random[1]) * exp(-fixed[2] * x)),
                 max.iter = 15, m = 3, M.IS = 80)
  snl <- simulate(fnl, nsim = 2, seed = 7)
  expect_equal(dim(snl), c(N, 2L))
  expect_true(all(is.finite(as.matrix(snl))))
})

test_that("NA values are dropped consistently across y, X, Z, and groups", {
  set.seed(14)
  n <- 15; ni <- 4; N <- n * ni
  g <- rep(seq_len(n), each = ni)
  x1 <- rnorm(N)
  t_s <- rep(seq(-1, 1, length.out = ni), n)
  b <- rnorm(n, 0, 0.3)
  y <- 1 + 0.7 * x1 + b[g] + rnorm(N, 0, 0.3)
  dat <- data.frame(y = y, x1 = x1, t_s = t_s, id = g)
  dat$y[2] <- NA
  dat$x1[5] <- NA
  dat$t_s[9] <- NA
  dat$id[14] <- NA

  set.seed(99)
  fit_na <- qr_lmm(y ~ x1, random = ~ 1 + t_s | id, data = dat,
                   max.iter = 20, m = 4, M.IS = 100)
  set.seed(99)
  fit_clean <- qr_lmm(y ~ x1, random = ~ 1 + t_s | id, data = stats::na.omit(dat),
                      max.iter = 20, m = 4, M.IS = 100)

  expect_equal(nobs(fit_na), N - 4L)
  expect_equal(unname(as.integer(fit_na$na.action)), c(2L, 5L, 9L, 14L))
  expect_equal(coef(fit_na), coef(fit_clean))
  expect_equal(logLik(fit_na), logLik(fit_clean))

  # NLMM formula NA handling
  dat_nl <- data.frame(
    y = (4 + b[g]) * exp(-0.4 * rep(seq(0.5, 3, length.out = ni), n)) + rnorm(N, 0, 0.2),
    x = rep(seq(0.5, 3, length.out = ni), n),
    id = g
  )
  dat_nl$y[1] <- NA
  dat_nl$x[6] <- NA
  dat_nl$id[11] <- NA
  fnl_na <- qr_nlmm(y ~ (fixed[1] + random[1]) * exp(-fixed[2] * x),
                    data = dat_nl, groups = "id", initial = c(4, 0.4),
                    max.iter = 15, m = 3, M.IS = 80)
  expect_equal(nobs(fnl_na), N - 3L)
  expect_equal(unname(as.integer(fnl_na$na.action)), c(1L, 6L, 11L))
})

test_that("summary() formats tiny p-values cleanly and reports convergence", {
  set.seed(15)
  n <- 20; ni <- 5; N <- n * ni
  g <- rep(seq_len(n), each = ni)
  x1 <- rnorm(N)
  y <- 5.0 + 3.0 * x1 + rnorm(n, 0, 0.2)[g] + rnorm(N, 0, 0.15)
  dat <- data.frame(y = y, x1 = x1, id = g)
  fit <- qr_lmm(y ~ x1, random = ~ 1 | id, data = dat,
                max.iter = 30, m = 5, M.IS = 150)
  txt <- capture.output(print(summary(fit)))
  expect_false(any(grepl("\\b0\\.0000\\b", txt)))
  expect_true(any(grepl("<\\s*2e-16", txt)))
  expect_true(any(grepl("^Convergence:", txt)))
})

test_that("inst/CITATION is valid", {
  skip_if_not(file.exists(system.file("CITATION", package = "qrMixed")))
  expect_s3_class(utils::citation("qrMixed"), "citation")
})
