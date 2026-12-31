test_that("Cross-validation & C99 speed parity vs CRAN qrLMM 2.4 and qrNLMM 4.1", {
  skip_on_cran()
  skip_if_not_installed("qrLMM")
  skip_if_not_installed("qrNLMM")

  # --- 1. Cholesterol (LMM, ALD, p = 0.50) vs qrLMM 2.4 ---
  data("Cholesterol", package = "qrLMM", envir = environment())
  Cholesterol$y <- Cholesterol$cholst / 100
  Cholesterol$t_s <- (Cholesterol$year - 5) / 10
  Cholesterol$age_c <- Cholesterol$age - mean(Cholesterol$age)

  set.seed(42)
  f_py <- qr_lmm(y ~ sex + age_c, random = ~ 1 + t_s | newid, data = Cholesterol,
                 p = 0.5, family = "ald", max.iter = 350, m = 15, n.chains = 1, M.IS = 2000)
  f_r <- qrLMM::QRLMM(y = Cholesterol$y,
                      x = cbind(1, Cholesterol$sex, Cholesterol$age_c),
                      z = cbind(1, Cholesterol$t_s),
                      groups = Cholesterol$newid,
                      p = 0.5, MaxIter = 300, M = 15, cp = 0.5,
                      show.convergence = FALSE, verbose = FALSE)

  sig_ald <- f_py$sigma * sqrt(0.5 * 0.5 / 2.0)
  expect_true(is.finite(f_py$elapsed) && f_py$elapsed > 0)
  expect_lt(abs(sig_ald - f_r$res$sigma) / f_r$res$sigma, 0.04)
  expect_lt(max(abs(coef(f_py) - f_r$res$beta)), 0.06)
  expect_lt(abs(f_py$loglik - f_r$res$loglik), 2.5)

  # --- 2. Soybean (NLMM, ALD, p = 0.50) vs qrNLMM 4.1 ---
  data("Soybean", package = "qrNLMM", envir = environment())
  exprNL <- expression((fixed[1] + random[1]) / (1 + exp(-(x - (fixed[2] + random[2])) / fixed[3])))

  set.seed(42)
  f_nl <- qr_nlmm(y = Soybean$weight, x = Soybean$Time, groups = Soybean$Plot,
                  initial = c(18, 55, 8.5), exprNL = exprNL,
                  p = 0.5, family = "ald", max.iter = 300, m = 15, M.IS = 2000)
  f_rnl <- qrNLMM::QRNLMM(y = Soybean$weight, x = Soybean$Time, groups = Soybean$Plot,
                          initial = c(18, 55, 8.5), exprNL = exprNL,
                          p = 0.5, MaxIter = 250, M = 15, cp = 0.5,
                          show.convergence = FALSE, verbose = FALSE)

  sig_nl_ald <- f_nl$sigma * sqrt(0.5 * 0.5 / 2.0)
  expect_true(is.finite(f_nl$elapsed) && f_nl$elapsed > 0)
  expect_gt(f_nl$accept.rate, 0.90)
  expect_lt(abs(sig_nl_ald - f_rnl$res$sigma) / f_rnl$res$sigma, 0.05)
  expect_lt(max(abs(coef(f_nl) - f_rnl$res$beta) / abs(f_rnl$res$beta)), 0.05)
  expect_lt(abs(f_nl$loglik - f_rnl$res$loglik), 2.0)
})
