test_that("the bands of the coefficient profiles have the same height in all panels", {
  cf <- cbind(a = c(1, 1.5, 2), b = c(0.010, 0.011, 0.010), c = c(-3, -3, -3))
  se <- cbind(c(0.2, 0.2, 0.2), c(0.002, 0.003, 0.002), c(1, 1, 1))
  z <- 1.959964
  lim <- qrMixed:::.profile_limits(cf, se)
  share <- colMeans(2 * z * se) / (lim[2, ] - lim[1, ])
  expect_equal(unname(share), rep(unname(share[1]), 3))
  expect_true(all(lim[1, ] <= apply(cf - z * se, 2, min) + 1e-12))
  expect_true(all(lim[2, ] >= apply(cf + z * se, 2, max) - 1e-12))
  # The coefficient that changes most with p keeps its own range
  expect_equal(unname(lim[, 1]), c(1 - 0.2 * z, 2 + 0.2 * z))

  # Missing standard errors
  se[, 2] <- NA
  expect_true(all(is.finite(qrMixed:::.profile_limits(cf, se))))
  expect_equal(unname(qrMixed:::.profile_limits(cf, se * NA)[, 1]), c(1, 2))
})
