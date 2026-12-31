# Independent reference for Z-GHST tail probabilities: integrate the normal
# mean-variance mixture over the log of the gamma mixing precision.
ref_tail_zghst <- function(z, p, nu) {
  th <- vartheta_p(p, "zghst", nu)
  f <- function(l) {
    g <- exp(l)
    pnorm((z - th / g) * sqrt(g), lower.tail = z < 0) *
      exp(dgamma(g, nu / 2, nu / 2, log = TRUE) + l)
  }
  br <- c(-120, -80, -50, -40, -30, -25, -20, -15, -10, -5, -2, 0, 2, 4, 8)
  sum(vapply(seq_len(length(br) - 1L), function(i) {
    integrate(f, br[i], br[i + 1L], rel.tol = 1e-9, subdivisions = 1000L)$value
  }, numeric(1L)))
}

test_that("pzgh() is correct far in the tails", {
  for (nu in c(1.5, 4)) {
    for (z in c(-1e6, -1e4, -300, 300, 1e4, 1e8)) {
      expect_lt(abs(pzgh(z, p = 0.25, family = "zghst", nu = nu,
                         lower.tail = z < 0) - ref_tail_zghst(z, 0.25, nu)), 1e-7)
    }
  }
  z <- c(-10^seq(6, 0, by = -0.1), 0, 10^seq(0, 6, by = 0.1))
  fams <- list(c("zvg", 1), c("zvg", 5), c("zghst", 1.5), c("zghst", 30),
               c("znig", 0.01), c("znig", 1), c("zhd", 0.05), c("zgh_half", 1))
  for (a in fams) {
    for (p in c(0.1, 0.5, 0.9)) {
      cdf <- pzgh(z, p = p, family = a[1L], nu = as.numeric(a[2L]))
      expect_gt(min(diff(cdf)), -1e-7)
      expect_lt(cdf[1L], 1e-3)
      expect_gt(cdf[length(cdf)], 1 - 1e-3)
    }
  }
})

test_that("pzgh() and dzgh() handle missing and infinite arguments", {
  for (fam in c("ald", "zvg", "zghst", "znig")) {
    expect_equal(pzgh(c(NA, -Inf, Inf), p = 0.25, family = fam), c(NA, 0, 1))
    expect_equal(dzgh(c(NA, -Inf, Inf), p = 0.25, family = fam), c(NA, 0, 0))
  }
})

test_that("qzgh() works for very heavy tails", {
  pr <- c(0.001, 0.5, 0.999)
  q <- expect_silent(qzgh(pr, p = 0.25, family = "zghst", nu = 0.5))
  expect_true(all(is.finite(q)) && !is.unsorted(q))
  expect_gt(q[3L], 1e6)
  expect_equal(pzgh(q, p = 0.25, family = "zghst", nu = 0.5), pr, tolerance = 1e-6)
  expect_equal(ref_tail_zghst(q[3L], 0.25, 0.5), 0.001, tolerance = 0.05)
})

test_that("VarCorr() handles zero variances", {
  set.seed(21)
  id <- rep(1:15, each = 4)
  z <- cbind(a = 1, b = rep(c(-1, 0, 1, 2), 15))
  y <- rnorm(15)[id] + rnorm(60, sd = 0.4)
  fit <- qr_lmm(y, z, z, id, max.iter = 20, m = 3, M.IS = 60, verbose = FALSE)
  expect_equal(VarCorr(fit)$cor, cov2cor(fit$Psi))
  fit$Psi[2L, ] <- 0
  fit$Psi[, 2L] <- 0
  vc <- VarCorr(fit)
  expect_equal(unname(vc$cor), matrix(c(1, NA, NA, 1), 2L))
  expect_output(print(vc), "Std.Dev.")
  fit$Psi[] <- 0
  expect_equal(unname(diag(VarCorr(fit)$cor)), c(1, 1))
})

test_that("refits keep the nu grid and bootstrap reports convergence", {
  set.seed(3)
  id <- rep(1:20, each = 5)
  X <- matrix(1, 100, 1)
  y <- rnorm(20)[id] + rnorm(100, sd = 0.5)
  gr <- c(3, 3.5, 4)
  fit <- qr_lmm(y, X, X, id, family = "zghst", nu.grid = gr, tol = 0.5,
                max.iter = 100, m = 4, M.IS = 60, verbose = FALSE)
  expect_equal(fit$nu.grid, gr)
  for (type in c("parametric", "cluster")) {
    bt <- boot_qrMixed(fit, B = 4L, type = type, seed = 1, verbose = FALSE)
    nu_b <- bt$replicates[, "nu"]
    expect_true(all(nu_b >= 3 - 1e-8 & nu_b <= 4 + 1e-8))
    # The loose tolerance is inherited, so every refit converges
    expect_equal(bt$n.converged, 4L)
    expect_equal(bt$converged, rep(TRUE, 4L))
  }
  expect_output(print(bt), "4 of 4 completed, 4 converged")
  fit$tol <- 1e-12
  bt0 <- boot_qrMixed(fit, B = 2L, seed = 1, max.iter = 20, verbose = FALSE)
  expect_equal(c(bt0$n.success, bt0$n.converged), c(2L, 0L))
  expect_output(print(summary(bt0)), "2 of 2 completed, 0 converged")
  cc <- compare_covariances(fit, structures = c("pdDiag", "pdIdent"))
  expect_true(all(cc$table$nu >= 3 - 1e-8 & cc$table$nu <= 4 + 1e-8))

  tt <- rep(1:5, 20)
  yn <- (4 + rnorm(20, sd = 0.3)[id]) * exp(-0.4 * tt) + rnorm(100, sd = 0.1)
  fn <- qr_nlmm(yn, tt, id, initial = c(4, 0.4),
                exprNL = expression((fixed[1] + random[1]) * exp(-fixed[2] * x)),
                family = "zghst", nu.grid = gr, max.iter = 20, m = 3,
                M.IS = 60, verbose = FALSE)
  for (type in c("parametric", "cluster")) {
    bn <- boot_qrMixed(fn, B = 2L, type = type, seed = 1, verbose = FALSE)
    nu_b <- bn$replicates[, "nu"]
    expect_true(bn$n.success == 2L && all(nu_b >= 3 - 1e-8 & nu_b <= 4 + 1e-8))
  }
})
