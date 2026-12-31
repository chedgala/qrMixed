# Centralized validation, family/covariance encoding, and shared helpers

.qrmixed_families <- c("ald", "zvg", "zghst", "znig", "zhd", "zgh_half")
.qrmixed_covs     <- c("pdSymm", "pdDiag", "pdIdent", "pdCompSymm")

.match_family <- function(family) {
  if (!is.character(family) || length(family) != 1L || is.na(family)) {
    stop("'family' must be a single character string.", call. = FALSE)
  }
  fam <- match.arg(tolower(family), .qrmixed_families)
  idx <- match(fam, .qrmixed_families) - 1L
  list(name = fam, code = as.integer(idx))
}

.match_cov <- function(covariance) {
  if (!is.character(covariance) || length(covariance) != 1L || is.na(covariance)) {
    stop("'covariance' must be a single character string.", call. = FALSE)
  }
  cs <- match.arg(covariance, .qrmixed_covs)
  idx <- match(cs, .qrmixed_covs) - 1L
  list(name = cs, code = as.integer(idx))
}

.default_nu <- function(fam_name) {
  switch(fam_name,
         ald = 1.0,
         zvg = 2.5,
         zghst = 5.0,
         1.5)
}

# Widened default shape grids so interior MLEs are captured cleanly on
# heavy-tailed and near-Gaussian datasets alike, while respecting regularity
# floors (Z-VG nu >= 1.0 avoids the non-C^1, unbounded-score regime of
# Proposition 2(b) on (0.5, 1); Z-GHST nu >= 1.5).
.default_nu_grid <- function(fam_name, G = 15L) {
  if (fam_name == "ald") return(1.0)
  if (fam_name == "zvg") return(exp(seq(log(1.0), log(40.0), length.out = G)))
  if (fam_name == "zghst") return(exp(seq(log(1.5), log(60.0), length.out = G)))
  exp(seq(log(0.05), log(40.0), length.out = G))
}

.cov_n_params <- function(q, cov_name) {
  switch(cov_name,
         pdSymm     = as.integer(q * (q + 1L) / 2L),
         pdDiag     = as.integer(q),
         pdIdent    = 1L,
         pdCompSymm = if (q == 1L) 1L else 2L)
}

.pack_cov_alpha <- function(Psi, cov_name) {
  q <- nrow(Psi)
  if (cov_name == "pdSymm") {
    vals <- Psi[lower.tri(Psi, diag = TRUE)]
    nms <- character(length(vals))
    idx <- 1L
    for (j in seq_len(q)) {
      for (l in j:q) {
        nms[idx] <- paste0("Psi[", l, ",", j, "]")
        idx <- idx + 1L
      }
    }
    names(vals) <- nms
    return(vals)
  }
  if (cov_name == "pdDiag") {
    vals <- diag(Psi)
    names(vals) <- paste0("Psi[", seq_len(q), ",", seq_len(q), "]")
    return(vals)
  }
  if (cov_name == "pdIdent") {
    return(c("Psi.diag" = mean(diag(Psi))))
  }
  if (cov_name == "pdCompSymm") {
    if (q == 1L) return(c("Psi.diag" = Psi[1L, 1L]))
    return(c("Psi.diag" = Psi[1L, 1L], "Psi.off" = Psi[1L, 2L]))
  }
  numeric(0L)
}

.safe_inv_info <- function(Ie) {
  Ie <- 0.5 * (Ie + t(Ie))
  inv <- tryCatch(solve(Ie), error = function(e) NULL)
  if (!is.null(inv) && all(is.finite(inv))) {
    return(0.5 * (inv + t(inv)))
  }
  eg <- eigen(Ie, symmetric = TRUE)
  tol <- max(eg$values) * 1e-10
  inv_vals <- ifelse(eg$values > tol, 1.0 / eg$values, 0.0)
  inv <- eg$vectors %*% (inv_vals * t(eg$vectors))
  0.5 * (inv + t(inv))
}

.validate_prob <- function(p) {
  if (!is.numeric(p) || length(p) < 1L || anyNA(p) || any(!is.finite(p)) ||
      any(p <= 0) || any(p >= 1)) {
    stop("'p' must contain finite values strictly in (0, 1).", call. = FALSE)
  }
  as.double(p)
}

.validate_controls <- function(max.iter, m, c, tol, M.IS, n) {
  max.iter <- as.integer(max.iter)
  m <- as.integer(m)
  M.IS <- as.integer(M.IS)
  c <- as.double(c)
  tol <- as.double(tol)
  if (length(max.iter) != 1L || is.na(max.iter) || max.iter < 10L) {
    stop("'max.iter' must be an integer >= 10.", call. = FALSE)
  }
  if (length(m) != 1L || is.na(m) || m < 1L) {
    stop("'m' must be a positive integer.", call. = FALSE)
  }
  if (length(c) != 1L || is.na(c) || c <= 0 || c >= 1) {
    stop("'c' must be a single numeric value strictly in (0, 1).", call. = FALSE)
  }
  if (length(tol) != 1L || is.na(tol) || tol <= 0) {
    stop("'tol' must be a positive numeric scalar.", call. = FALSE)
  }
  if (length(M.IS) != 1L || is.na(M.IS) || M.IS < 50L) {
    stop("'M.IS' must be an integer >= 50.", call. = FALSE)
  }
  list(max.iter = max.iter, m = m, c = c, tol = tol, M.IS = M.IS)
}

.order_by_group <- function(groups) {
  if (anyNA(groups)) stop("'groups' must not contain NA values.", call. = FALSE)
  g_fac <- factor(groups)
  ord <- order(g_fac)
  g_ord <- g_fac[ord]
  rl <- rle(as.integer(g_ord))
  ni <- as.integer(rl$lengths)
  starts <- as.integer(c(0L, cumsum(ni[-length(ni)])))
  list(
    order = ord,
    inv_order = order(ord),
    levels = levels(g_fac),
    groups_ord = g_ord,
    starts = starts,
    ni = ni,
    n = length(ni)
  )
}

.default_init_sigma <- function(res0, fam_name, p) {
  mad_s <- stats::median(abs(res0)) / 0.67448975
  if (!is.finite(mad_s) || mad_s <= 0) mad_s <- stats::sd(res0)
  if (!is.finite(mad_s) || mad_s <= 0) mad_s <- 1.0
  if (fam_name == "ald") {
    return(max(mean(abs(res0)) * sqrt(2.0 / max(p * (1.0 - p), 0.05)) * 0.5, 1e-3))
  }
  max(mad_s * 0.7, 1e-3)
}

.parse_random_formula <- function(random) {
  if (!inherits(random, "formula") || length(random) != 2L) {
    stop("'random' must be a one-sided formula of the form ~ terms | group.",
         call. = FALSE)
  }
  rhs <- random[[2L]]
  if (!is.call(rhs) || !identical(rhs[[1L]], as.name("|"))) {
    stop("'random' must include a grouping bar '|', e.g., ~ 1 + time | id.",
         call. = FALSE)
  }
  z_form <- as.formula(call("~", rhs[[2L]]), env = environment(random))
  g_expr <- rhs[[3L]]
  list(z_formula = z_form, group_expr = g_expr, group_name = deparse(g_expr))
}
