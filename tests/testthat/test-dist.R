test_that("GIG C99 sampler matches analytical moments across critical regimes", {
  set.seed(1234)
  N <- 40000L
  cases <- list(
    list(lam = 2.5,    chi = 0.0,  psi = 5.0),
    list(lam = -2.5,   chi = 5.0,  psi = 0.0),
    list(lam = -0.5,   chi = 1.5,  psi = 1.5),
    list(lam = 0.5,    chi = 0.8,  psi = 3.0),
    list(lam = 0.9691, chi = 0.3,  psi = 2.94),
    list(lam = 0.999,  chi = 0.01, psi = 3.0),
    list(lam = 0.0,    chi = 0.5,  psi = 0.5),
    list(lam = -0.3,   chi = 0.4,  psi = 0.4)
  )
  for (cs in cases) {
    x <- rgig(N, cs$lam, cs$chi, cs$psi)
    expect_true(all(is.finite(x) & x > 0))
    m1_th <- .Call(qrMixed:::C_qrmixed_gig_moment, cs$lam, cs$chi, cs$psi, 1L)
    m2_th <- .Call(qrMixed:::C_qrmixed_gig_moment, cs$lam, cs$chi, cs$psi, 2L)
    if (is.finite(m2_th)) {
      se <- sqrt(max(m2_th - m1_th^2, 0) / N)
      expect_lt(abs(mean(x) - m1_th) / se, 4.5)
    } else {
      expect_lt(abs(mean(x) - m1_th) / m1_th, 0.08)
    }
  }
})

test_that("All 6 Z-GH densities integrate to 1 and satisfy F(0) = p", {
  fams <- list(
    c("ald", 1.0), c("zvg", 2.5), c("zghst", 2.0),
    c("zghst", 4.5), c("znig", 1.5), c("zhd", 1.5), c("zgh_half", 1.5)
  )
  for (fn in fams) {
    fam <- fn[1L]
    nu <- as.numeric(fn[2L])
    for (p in c(0.15, 0.50, 0.85)) {
      left <- stats::integrate(dzgh, -Inf, 0, p = p, family = fam, nu = nu, rel.tol = 1e-7)$value
      right <- stats::integrate(dzgh, 0, Inf, p = p, family = fam, nu = nu, rel.tol = 1e-7)$value
      expect_equal(left + right, 1.0, tolerance = 1e-5)
      expect_equal(left, p, tolerance = 1e-5)
      expect_equal(pzgh(0, p = p, family = fam, nu = nu), p, tolerance = 1e-8)
    }
  }
})

test_that("Exact nestings: Z-VG(1) == ALD and Z-GHST(p=0.5) == Student-t", {
  zs <- seq(-4, 4, length.out = 50)
  for (p in c(0.1, 0.25, 0.5, 0.9)) {
    l1 <- dzgh(zs, mu = 0.3, sigma = 1.7, p = p, family = "zvg", nu = 1.0, log = TRUE)
    l2 <- dzgh(zs, mu = 0.3, sigma = 1.7, p = p, family = "ald", log = TRUE)
    expect_equal(l1, l2, tolerance = 1e-11)
  }
  for (nu in c(1.5, 3.0, 7.0)) {
    l1 <- dzgh(zs, mu = -0.2, sigma = 1.4, p = 0.5, family = "zghst", nu = nu, log = TRUE)
    l2 <- stats::dt((zs + 0.2) / 1.4, df = nu, log = TRUE) - log(1.4)
    expect_equal(l1, l2, tolerance = 1e-11)
  }
  # Exact Student-t weights at p = 0.5
  w <- zgh_weights(c(0, 2, 10), p = 0.5, family = "zghst", nu = 4)
  expect_equal(w, 5 / (4 + c(0, 4, 100)), tolerance = 1e-12)
})

test_that("GIG C99 sampler terminates cleanly under extreme omega and non-finite bounds", {
  set.seed(99)
  x1 <- rgig(200L, -2.0, 1e12, 1.5)
  x2 <- rgig(200L,  0.5, 1e16, 2.0)
  x3 <- rgig(200L, -1.5, 1e-10, 1e-10)
  x4 <- rgig(50L,  -2.0, Inf, 1.5)
  for (x in list(x1, x2, x3, x4)) {
    expect_true(all(is.finite(x) & x > 0))
  }
})
