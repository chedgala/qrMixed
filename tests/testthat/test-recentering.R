# After every iteration the averaged random effects carry no component along the
# intercept and subject-level covariates; with q = 1 this holds for any Psi.
sim_re <- function(seed) {
  set.seed(seed)
  n <- 40; ni <- 5
  id <- rep(seq_len(n), each = ni)
  w <- rnorm(n)
  data.frame(id = id, w = w[id], t = rep(seq(-1, 1, length.out = ni), n),
             b = rnorm(n, 0, 1)[id], e = rnorm(n * ni, 0, 0.3))
}

test_that("LMM random effects are orthogonal to subject-level fixed effects", {
  d <- sim_re(1)
  d$y <- 2 + 0.5 * d$w + d$t + d$b + d$e
  fit <- qr_lmm(y ~ w + t, random = ~ 1 | id, data = d, p = 0.5, family = "znig",
                max.iter = 60, m = 5, M.IS = 50)
  r <- as.numeric(as.matrix(fit$ranef)); w <- d$w[!duplicated(d$id)]
  expect_lt(abs(mean(r)), 1e-6)
  expect_lt(abs(mean(r * w)), 1e-6)
})

test_that("NLMM random effects are orthogonal to subject-level fixed effects", {
  d <- sim_re(2)
  d$y <- (3 + 0.5 * d$w + d$b) * exp(-0.4 * (d$t + 1)) + 0.3 * d$e
  fit <- qr_nlmm(d$y, d$t + 1, d$id, initial = c(3, 0.5, 0.4),
                 exprNL = expression((fixed[1] + fixed[2] * covar[1] + random[1]) *
                                       exp(-fixed[3] * x)),
                 covar = matrix(d$w, ncol = 1), p = 0.5, family = "znig",
                 max.iter = 60, m = 5, M.IS = 50)
  r <- as.numeric(as.matrix(fit$ranef)); w <- d$w[!duplicated(d$id)]
  expect_lt(abs(mean(r)), 1e-6)
  expect_lt(abs(mean(r * w)), 1e-6)
})

test_that("re-centering stays active in Phase 2 and lowers seed-to-seed noise", {
  skip_on_cran()
  d <- sim_re(3)
  d$y <- 2 + 0.5 * d$w + d$t + d$b + d$e
  est <- sapply(1:6, function(s) {
    set.seed(s)
    f <- qr_lmm(y ~ w + t, random = ~ 1 | id, data = d, p = 0.5, family = "ald",
                max.iter = 200, m = 5, M.IS = 50)
    c(coef(f)[1:2], f$se.beta[1:2])
  })
  expect_true(all(apply(est[1:2, ], 1, sd) < 0.05 * rowMeans(est[3:4, ])))
})
