# The starting value of Psi must follow the scale of each random effect, so that
# changing the units of a covariate or of an effect does not change the fit.

test_that("qr_lmm() does not depend on the units of the random-effect columns", {
  set.seed(11)
  n <- 40L; ni <- 5L
  g <- rep(seq_len(n), each = ni)
  t <- rep(seq(0, 1, length.out = ni), n)
  b <- cbind(rnorm(n, 0, 0.5), rnorm(n, 0, 0.8))
  y <- 1 + 0.5 * t + b[g, 1] + b[g, 2] * t + rzgh(n * ni, 0, 0.3, 0.5, "ald")
  fit <- function(u) {
    set.seed(1)
    qr_lmm(y, cbind(1, t * u), cbind(1, t * u), g, p = 0.5, family = "ald",
           max.iter = 150L, m = 5L, M.IS = 200L, verbose = FALSE)
  }
  f1 <- fit(1); f2 <- fit(0.01)
  D <- diag(c(1, 0.01))
  expect_equal(f2$loglik, f1$loglik, tolerance = 1e-4)
  expect_equal(unname(D %*% f2$Psi %*% D), unname(f1$Psi), tolerance = 1e-3)
  expect_equal(unname(f2$beta) * c(1, 0.01), unname(f1$beta), tolerance = 1e-3)
})

test_that("qr_nlmm() does not depend on the scale of the random effects", {
  set.seed(12)
  n <- 25L; tt <- c(5, 15, 25, 35, 45, 55, 65, 80); ni <- length(tt)
  g <- rep(seq_len(n), each = ni); x <- rep(tt, n)
  y <- 3 + rnorm(n, 0, 0.2)[g] - log1p(exp(-(x - 50 - rnorm(n, 0, 3)[g]) / 8)) +
    rzgh(n * ni, 0, 0.05, 0.5, "ald")
  fit <- function(e) {
    set.seed(1)
    qr_nlmm(y, x, g, initial = c(3, 50, 8), exprNL = e, p = 0.5, family = "ald",
            max.iter = 150L, m = 5L, M.IS = 200L, verbose = FALSE)
  }
  f1 <- fit(expression(fixed[1] + random[1] -
    log(1 + exp(-(x - fixed[2] - random[2]) / fixed[3]))))
  f2 <- fit(expression(fixed[1] + random[1] -
    log(1 + exp(-(x - fixed[2] - 10 * random[2]) / fixed[3]))))
  D <- diag(c(1, 10))
  expect_equal(f2$loglik, f1$loglik, tolerance = 1e-3)
  expect_equal(unname(D %*% f2$Psi %*% D), unname(f1$Psi), tolerance = 1e-2)
  expect_gt(sqrt(f1$Psi[2, 2]), 1.5)
})
