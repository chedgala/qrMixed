test_that("RPN bytecode VM matches R and stats::deriv to < 1e-11", {
  expr_chr <- "(fixed[1] + random[1]) / (1 + exp(-(x - (fixed[2] + random[2])) / fixed[3]))"
  k <- 3L; q <- 2L
  bc <- qrMixed:::.compile_expr_bytecode(expr_chr, k = k, q = q, nc = 0L)
  jb <- qrMixed:::.compile_jacobian_bytecode(expr_chr, k = k, q = q, nc = 0L, target = "fixed")
  jbi <- qrMixed:::.compile_jacobian_bytecode(expr_chr, k = k, q = q, nc = 0L, target = "random")
  expect_false(is.null(bc))
  expect_false(is.null(jb))
  expect_false(is.null(jbi))

  x <- c(14, 28, 42, 56, 70, 84)
  fixed <- c(19.0, 55.0, 8.5)
  random <- c(1.2, -2.5)
  val_c <- .Call(qrMixed:::C_qrmixed_eval_bc, x, fixed, random, numeric(0), 0L,
                 bc$ops, bc$args, bc$consts)
  val_r <- (fixed[1] + random[1]) / (1 + exp(-(x - (fixed[2] + random[2])) / fixed[3]))
  expect_equal(val_c, val_r, tolerance = 1e-12)

  # Symbolic Jacobian vs R deriv()
  d_expr <- stats::deriv(
    ~(f1 + r1) / (1 + exp(-(x - (f2 + r2)) / f3)),
    c("f1", "f2", "f3", "r1", "r2"),
    function.arg = c("x", "f1", "f2", "f3", "r1", "r2")
  )
  g_r <- attr(d_expr(x, fixed[1], fixed[2], fixed[3], random[1], random[2]), "gradient")
  for (r in seq_len(k)) {
    o0 <- jb$op_starts[r] + 1L; o1 <- jb$op_starts[r + 1L]
    c0 <- jb$const_starts[r] + 1L; c1 <- jb$const_starts[r + 1L]
    consts_r <- if (c1 >= c0) jb$consts[c0:c1] else numeric(0)
    gc <- .Call(qrMixed:::C_qrmixed_eval_bc, x, fixed, random, numeric(0), 0L,
                jb$ops[o0:o1], jb$args[o0:o1], consts_r)
    expect_equal(gc, as.numeric(g_r[, r]), tolerance = 1e-11)
  }
  for (r in seq_len(q)) {
    o0 <- jbi$op_starts[r] + 1L; o1 <- jbi$op_starts[r + 1L]
    c0 <- jbi$const_starts[r] + 1L; c1 <- jbi$const_starts[r + 1L]
    consts_r <- if (c1 >= c0) jbi$consts[c0:c1] else numeric(0)
    gc <- .Call(qrMixed:::C_qrmixed_eval_bc, x, fixed, random, numeric(0), 0L,
                jbi$ops[o0:o1], jbi$args[o0:o1], consts_r)
    expect_equal(gc, as.numeric(g_r[, k + r]), tolerance = 1e-11)
  }
})
