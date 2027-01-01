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

test_that("quantile levels keep the same colors: blue below, black median, red above", {
  cols <- qrMixed:::.quantile_colors
  expect_equal(cols(c(0.10, 0.50, 0.90)), c("#1B4F72", "#000000", "#C0392B"))
  expect_equal(cols(0.50), "#000000")
  five <- cols(c(0.05, 0.25, 0.50, 0.75, 0.95))
  expect_equal(five[c(1, 3, 5)], c("#1B4F72", "#000000", "#C0392B"))
  expect_equal(length(unique(five)), 5L)
})

test_that("the median is solid and thick, and the other levels thin and dashed", {
  sty <- qrMixed:::.quantile_style(c(0.10, 0.50, 0.90))
  expect_equal(sty$linewidth, c(0.32, 0.85, 0.32))
  expect_equal(sty$linetype, c("dashed", "solid", "dashed"))
  expect_equal(qrMixed:::.quantile_style(0.9)$linetype, "solid")
})
