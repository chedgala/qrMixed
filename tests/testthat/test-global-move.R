test_that("the global move frees subjects trapped in a minor mode", {
  skip_on_cran()
  # Biexponential data for which the local proposal alone left one or more subjects
  # with a huge log-rate effect, inflating Psi[2,2] and biasing fixed[2].
  d <- local({
    set.seed(321087L)
    n <- 80L; ni <- 8L; N <- n * ni
    tv <- rep(c(0.25, 0.5, 1, 2, 4, 6, 10, 16), times = n)
    g <- rep(seq_len(n), each = ni)
    P <- matrix(c(2, 0.1, 0.3, 0.1, 0.06, 0.02, 0.3, 0.02, 0.6), 3, 3)
    b <- matrix(rnorm(n * 3), nrow = n, ncol = 3) %*% chol(P)
    e <- rzgh(N, 0, 0.35, 0.1, "zghst", 3)
    data.frame(y = (10 + b[g, 1]) * exp(-exp(-0.35 + b[g, 2]) * tv) +
                 (4 + b[g, 3]) * exp(-0.12 * tv) + e, t = tv, g = g)
  })
  fit <- qr_nlmm(d$y, d$t, d$g, initial = c(10, -0.35, 4),
                 exprNL = expression((fixed[1] + random[1]) * exp(-exp(fixed[2] + random[2]) * x) +
                                       (fixed[3] + random[3]) * exp(-0.12 * x)),
                 p = 0.1, family = "ald", max.iter = 200, m = 10, M.IS = 100)
  expect_lt(abs(unname(coef(fit))[2] + 0.35), 0.2)
  expect_lt(fit$Psi[2, 2], 0.3)
})

test_that("the information inverse does not depend on the parameter scales", {
  A <- crossprod(matrix(c(2, 1, 0, 1, 3, 1, 0, 1, 4), 3, 3))
  d <- c(1, 1e-9, 1e9)
  expect_equal(qrMixed:::.safe_inv_info(A * outer(d, d)) * outer(d, d), solve(A), tolerance = 1e-8)
})
