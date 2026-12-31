# RPN bytecode compiler for nonlinear expressions and symbolic Jacobians
# (with respect to both fixed[1..k] and random[1..q]).

.compile_expr_bytecode <- function(expr_chr, k, q, nc = 0L) {
  if (!is.character(expr_chr) || length(expr_chr) != 1L || !nzchar(trimws(expr_chr))) {
    return(NULL)
  }
  ast <- tryCatch(str2lang(expr_chr), error = function(e) NULL)
  if (is.null(ast)) return(NULL)

  ops <- integer(0L)
  args <- integer(0L)
  consts <- numeric(0L)
  ok <- TRUE
  stack_cur <- 0L
  stack_max <- 0L

  emit <- function(op, arg = 0L, pop = 0L, push = 0L) {
    if (!ok) return(invisible(NULL))
    ops <<- c(ops, as.integer(op))
    args <<- c(args, as.integer(arg))
    stack_cur <<- stack_cur - as.integer(pop) + as.integer(push)
    if (stack_cur < 0L || stack_cur > 256L) {
      ok <<- FALSE
      return(invisible(NULL))
    }
    if (stack_cur > stack_max) stack_max <<- stack_cur
    invisible(NULL)
  }

  add_const <- function(val) {
    val <- as.numeric(val)
    if (length(val) != 1L || !is.finite(val)) {
      ok <<- FALSE
      return(0L)
    }
    consts <<- c(consts, val)
    length(consts) - 1L
  }

  unary_map <- c(
    exp      = 20L,
    log      = 21L,
    sinh     = 23L,
    cosh     = 24L,
    sqrt     = 25L,
    pnorm    = 26L,
    dnorm    = 27L,
    asin     = 28L,
    acos     = 29L,
    atan     = 30L,
    lgamma   = 31L,
    digamma  = 32L,
    trigamma = 33L,
    psigamma = 34L,
    sin      = 36L,
    cos      = 37L,
    tan      = 38L,
    gamma    = 39L
  )

  binary_map <- c(
    "+" = 10L,
    "-" = 11L,
    "*" = 12L,
    "/" = 13L,
    "^" = 14L
  )

  compile_node <- function(node) {
    if (!ok) return(invisible(NULL))
    if (is.numeric(node) && length(node) == 1L) {
      c_idx <- add_const(node)
      emit(1L, c_idx, pop = 0L, push = 1L)
      return(invisible(NULL))
    }
    if (is.symbol(node)) {
      nm <- as.character(node)
      if (nm == "x") {
        emit(2L, 0L, pop = 0L, push = 1L)
        return(invisible(NULL))
      }
      if (nm == "pi") {
        c_idx <- add_const(pi)
        emit(1L, c_idx, pop = 0L, push = 1L)
        return(invisible(NULL))
      }
      ok <<- FALSE
      return(invisible(NULL))
    }
    if (is.call(node)) {
      fn_sym <- node[[1L]]
      if (!is.symbol(fn_sym)) {
        ok <<- FALSE
        return(invisible(NULL))
      }
      fn <- as.character(fn_sym)
      n_args <- length(node) - 1L

      if (fn == "(" && n_args == 1L) {
        compile_node(node[[2L]])
        return(invisible(NULL))
      }
      if (fn == "[") {
        if (!is.symbol(node[[2L]])) {
          ok <<- FALSE
          return(invisible(NULL))
        }
        vname <- as.character(node[[2L]])
        if (vname == "fixed" && n_args == 2L && is.numeric(node[[3L]]) && length(node[[3L]]) == 1L) {
          idx <- as.integer(node[[3L]])
          if (is.na(idx) || idx < 1L || idx > k) {
            ok <<- FALSE
            return(invisible(NULL))
          }
          emit(3L, idx - 1L, pop = 0L, push = 1L)
          return(invisible(NULL))
        }
        if (vname == "random" && n_args == 2L && is.numeric(node[[3L]]) && length(node[[3L]]) == 1L) {
          idx <- as.integer(node[[3L]])
          if (is.na(idx) || idx < 1L || idx > q) {
            ok <<- FALSE
            return(invisible(NULL))
          }
          emit(4L, idx - 1L, pop = 0L, push = 1L)
          return(invisible(NULL))
        }
        if (vname == "covar") {
          idx_node <- if (n_args == 2L) {
            node[[3L]]
          } else if (n_args == 3L && identical(as.character(node[[3L]]), "")) {
            node[[4L]]
          } else {
            NULL
          }
          if (!is.null(idx_node) && is.numeric(idx_node) && length(idx_node) == 1L) {
            idx <- as.integer(idx_node)
            if (is.na(idx) || idx < 1L || idx > nc) {
              ok <<- FALSE
              return(invisible(NULL))
            }
            emit(5L, idx - 1L, pop = 0L, push = 1L)
            return(invisible(NULL))
          }
        }
        ok <<- FALSE
        return(invisible(NULL))
      }
      if (n_args == 1L && fn == "+") {
        compile_node(node[[2L]])
        return(invisible(NULL))
      }
      if (n_args == 1L && fn == "-") {
        compile_node(node[[2L]])
        emit(15L, 0L, pop = 1L, push = 1L)
        return(invisible(NULL))
      }
      if (n_args == 2L && fn %in% names(binary_map)) {
        compile_node(node[[2L]])
        compile_node(node[[3L]])
        emit(binary_map[[fn]], 0L, pop = 2L, push = 1L)
        return(invisible(NULL))
      }
      if (n_args == 1L && fn %in% names(unary_map)) {
        compile_node(node[[2L]])
        emit(unary_map[[fn]], 0L, pop = 1L, push = 1L)
        return(invisible(NULL))
      }
      if (n_args == 2L && fn == "log") {
        compile_node(node[[2L]])
        compile_node(node[[3L]])
        emit(22L, 0L, pop = 2L, push = 1L)
        return(invisible(NULL))
      }
      if (n_args == 2L && fn == "psigamma") {
        compile_node(node[[2L]])
        compile_node(node[[3L]])
        emit(35L, 0L, pop = 2L, push = 1L)
        return(invisible(NULL))
      }
    }
    ok <<- FALSE
    invisible(NULL)
  }

  compile_node(ast)
  if (!ok || length(ops) == 0L || stack_cur != 1L) return(NULL)
  list(
    ops = as.integer(ops),
    args = as.integer(args),
    consts = as.double(consts)
  )
}

# Compile symbolic Jacobian w.r.t. either "fixed" (n_out = k) or "random" (n_out = q)
.compile_jacobian_bytecode <- function(expr_chr, k, q, nc = 0L, target = c("fixed", "random")) {
  target <- match.arg(target)
  n_out <- if (target == "fixed") k else q
  prefix <- if (target == "fixed") "fx_var_" else "rn_var_"

  ast <- tryCatch(str2lang(expr_chr), error = function(e) NULL)
  if (is.null(ast)) return(NULL)

  to_named <- function(node) {
    if (is.call(node)) {
      if (is.symbol(node[[1L]]) && identical(as.character(node[[1L]]), "[")) {
        if (is.symbol(node[[2L]])) {
          vn <- as.character(node[[2L]])
          na <- length(node) - 1L
          if (vn == "fixed" && na == 2L && is.numeric(node[[3L]])) {
            return(as.name(paste0("fx_var_", as.integer(node[[3L]]))))
          }
          if (vn == "random" && na == 2L && is.numeric(node[[3L]])) {
            return(as.name(paste0("rn_var_", as.integer(node[[3L]]))))
          }
          if (vn == "covar") {
            idx_n <- if (na == 2L) node[[3L]] else if (na == 3L && identical(as.character(node[[3L]]), "")) node[[4L]] else NULL
            if (!is.null(idx_n) && is.numeric(idx_n)) {
              return(as.name(paste0("cv_var_", as.integer(idx_n))))
            }
          }
        }
      }
      fn <- node[[1L]]
      args <- lapply(as.list(node)[-1L], to_named)
      return(as.call(c(list(fn), args)))
    }
    node
  }

  to_indexed <- function(node) {
    if (is.symbol(node)) {
      nm <- as.character(node)
      if (grepl("^fx_var_[0-9]+$", nm)) {
        return(str2lang(paste0("fixed[", sub("^fx_var_", "", nm), "]")))
      }
      if (grepl("^rn_var_[0-9]+$", nm)) {
        return(str2lang(paste0("random[", sub("^rn_var_", "", nm), "]")))
      }
      if (grepl("^cv_var_[0-9]+$", nm)) {
        return(str2lang(paste0("covar[", sub("^cv_var_", "", nm), "]")))
      }
      return(node)
    }
    if (is.call(node)) {
      fn <- node[[1L]]
      args <- lapply(as.list(node)[-1L], to_indexed)
      return(as.call(c(list(fn), args)))
    }
    node
  }

  named_ast <- to_named(ast)
  ops_all <- integer(0L)
  args_all <- integer(0L)
  consts_all <- numeric(0L)
  op_starts <- integer(n_out + 1L)
  const_starts <- integer(n_out + 1L)

  for (r in seq_len(n_out)) {
    d_ast <- tryCatch(stats::D(named_ast, paste0(prefix, r)), error = function(e) NULL)
    if (is.null(d_ast)) return(NULL)
    idx_ast <- to_indexed(d_ast)
    d_chr <- paste(deparse(idx_ast, width.cutoff = 500L), collapse = " ")
    bc_r <- .compile_expr_bytecode(d_chr, k = k, q = q, nc = nc)
    if (is.null(bc_r)) return(NULL)
    ops_all <- c(ops_all, bc_r$ops)
    args_all <- c(args_all, bc_r$args)
    consts_all <- c(consts_all, bc_r$consts)
    op_starts[r + 1L] <- length(ops_all)
    const_starts[r + 1L] <- length(consts_all)
  }

  list(
    ops = as.integer(ops_all),
    args = as.integer(args_all),
    consts = as.double(consts_all),
    op_starts = as.integer(op_starts),
    const_starts = as.integer(const_starts)
  )
}
