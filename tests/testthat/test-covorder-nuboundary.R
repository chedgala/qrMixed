test_that("pdSymm covariance parameters keep C ordering for q = 3", {
  Psi <- matrix(c(11, 21, 31, 21, 22, 32, 31, 32, 33), 3L, 3L)
  a <- qrMixed:::.pack_cov_alpha(Psi, "pdSymm")
  expect_equal(names(a), c("Psi[1,1]", "Psi[2,1]", "Psi[2,2]",
                           "Psi[3,1]", "Psi[3,2]", "Psi[3,3]"))
  expect_equal(unname(a), c(11, 21, 22, 31, 32, 33))

  set.seed(11)
  n <- 30L; ni <- 6L; N <- n * ni
  id <- rep(seq_len(n), each = ni)
  tt <- rep(seq(-1, 1, length.out = ni), n)
  z <- cbind(1, tt, tt^2)
  b <- cbind(rnorm(n, sd = 1), rnorm(n, sd = 2), rnorm(n, sd = 0.5))
  y <- 1 + rowSums(z * b[id, ]) + rnorm(N, sd = 0.3)
  fit <- qr_lmm(y, matrix(1, N, 1), z, id, p = 0.5, family = "zvg",
                max.iter = 40L, m = 5L, M.IS = 100L, verbose = FALSE)
  last <- fit$history$alpha[fit$n.iter, ]
  expect_equal(last, fit$alpha, tolerance = 1e-8)
})

test_that("shape estimates at the end of the grid are flagged", {
  set.seed(12)
  n <- 30L; ni <- 5L; N <- n * ni
  id <- rep(seq_len(n), each = ni)
  y <- rnorm(n)[id] + rnorm(N, sd = 0.5)
  X <- matrix(1, N, 1)
  f_up <- qr_lmm(y, X, X, id, p = 0.5, family = "zghst", nu.grid = c(1.5, 1.7, 2),
                 max.iter = 40L, m = 5L, M.IS = 100L, verbose = FALSE)
  expect_equal(f_up$nu.boundary, "upper")
  expect_output(print(summary(f_up)), "end of its search grid")
  expect_true(all(is.na(intervals(f_up)$scale["nu", c("lower", "upper")])))
  f_ald <- qr_lmm(y, X, X, id, p = 0.5, family = "ald",
                  max.iter = 40L, m = 5L, M.IS = 100L, verbose = FALSE)
  expect_equal(f_ald$nu.boundary, "none")
})
