/*
 * Algorithm 2: Pure C99 Gauss-Newton Preconditioned SAEM for Z-GH Nonlinear
 * Mixed-Effects Quantile Regression using the RPN bytecode VM (zero R
 * callbacks), valid independence Metropolis-Hastings retaining rejections,
 * exact Phase-2 linearized normal equations, Proposition 4 covariance
 * projections, and heavy-tailed Student-t_5 IS observed log-likelihood.
 */

#include "qrmixed_internal.h"
#include <string.h>

static double nl_logsumexp(const double *a, int n) {
    double mx = a[0];
    for (int i = 1; i < n; ++i) if (a[i] > mx) mx = a[i];
    if (!R_FINITE(mx)) return mx;
    double s = 0.0;
    for (int i = 0; i < n; ++i) s += exp(a[i] - mx);
    return mx + log(s);
}

static void unpack_bc(SEXP s_bc, qr_bc_t *bc) {
    SEXP s_ops = VECTOR_ELT(s_bc, 0);
    SEXP s_args = VECTOR_ELT(s_bc, 1);
    SEXP s_consts = VECTOR_ELT(s_bc, 2);
    bc->n_ops = LENGTH(s_ops);
    bc->ops = INTEGER(s_ops);
    bc->args = INTEGER(s_args);
    bc->consts = REAL(s_consts);
    bc->n_consts = LENGTH(s_consts);
}

static void unpack_jbc(SEXP s_jbc, int n_out, qr_jac_bc_t *jbc) {
    jbc->n_out = n_out;
    jbc->ops = INTEGER(VECTOR_ELT(s_jbc, 0));
    jbc->args = INTEGER(VECTOR_ELT(s_jbc, 1));
    jbc->consts = REAL(VECTOR_ELT(s_jbc, 2));
    jbc->op_starts = INTEGER(VECTOR_ELT(s_jbc, 3));
    jbc->const_starts = INTEGER(VECTOR_ELT(s_jbc, 4));
}

static double nlmm_loglik_is(const double *y, const double *x, const double *covar,
                             int nc, const int *starts, const int *ni, int n, int N,
                             const qr_bc_t *bc, int k, int q,
                             const double *beta, double sigma, double p,
                             int fam, double nu, double vt,
                             const double *Psi, const double *ranef,
                             const double *ranef_cov, int max_ni,
                             int M_IS, double df_t) {
    double *L_psi = (double *)R_alloc((size_t)(q * q), sizeof(double));
    qr_chol(Psi, L_psi, q, 1e-10);
    double logdet_psi = qr_logdet_L(L_psi, q);
    double const_mvn = -0.5 * (double)q * log(2.0 * M_PI) - 0.5 * logdet_psi;

    double *Si   = (double *)R_alloc((size_t)(q * q), sizeof(double));
    double *Li   = (double *)R_alloc((size_t)(q * q), sizeof(double));
    double *zstd = (double *)R_alloc((size_t)q, sizeof(double));
    double *draw = (double *)R_alloc((size_t)q, sizeof(double));
    double *tmp  = (double *)R_alloc((size_t)q, sizeof(double));
    double *gi   = (double *)R_alloc((size_t)max_ni, sizeof(double));
    double *covi = (nc > 0) ? (double *)R_alloc((size_t)(max_ni * nc), sizeof(double)) : NULL;
    double *lw   = (double *)R_alloc((size_t)M_IS, sizeof(double));

    double total_ll = 0.0;
    for (int i = 0; i < n; ++i) {
        int s0 = starts[i], m_i = ni[i];
        if (nc > 0) {
            for (int c = 0; c < nc; ++c) {
                for (int j = 0; j < m_i; ++j) covi[j + c * m_i] = covar[(s0 + j) + c * N];
            }
        }
        const double *mu_b = ranef + i * q;
        const double *ci = ranef_cov + i * q * q;
        for (int a = 0; a < q * q; ++a) Si[a] = 1.25 * ci[a];
        qr_chol(Si, Li, q, 1e-8);
        double logdet_S = qr_logdet_L(Li, q);
        double const_t = Rf_lgammafn(0.5 * (df_t + (double)q)) -
                         Rf_lgammafn(0.5 * df_t) -
                         0.5 * (double)q * log(df_t * M_PI) - 0.5 * logdet_S;

        for (int ell = 0; ell < M_IS; ++ell) {
            double g = Rf_rchisq(df_t) / df_t;
            double inv_sqg = 1.0 / sqrt(g);
            double z2 = 0.0;
            for (int r = 0; r < q; ++r) {
                zstd[r] = norm_rand();
                z2 += zstd[r] * zstd[r];
            }
            for (int r = 0; r < q; ++r) {
                double acc = 0.0;
                for (int c = 0; c <= r; ++c) acc += Li[r * q + c] * zstd[c];
                draw[r] = mu_b[r] + acc * inv_sqg;
            }
            qr_eval_bc_subj(bc, x + s0, m_i, covi, nc, beta, k, draw, q, gi);
            double lp_y = 0.0;
            for (int j = 0; j < m_i; ++j) {
                lp_y += qr_logpdf_zgh(y[s0 + j], gi[j], sigma, p, fam, nu, vt);
            }
            qr_solve_L(L_psi, draw, tmp, q);
            double q_prior = 0.0;
            for (int r = 0; r < q; ++r) q_prior += tmp[r] * tmp[r];
            double lp_prior = const_mvn - 0.5 * q_prior;
            double lp_prop = const_t - 0.5 * (df_t + (double)q) * log1p(z2 / (g * df_t));
            lw[ell] = lp_y + lp_prior - lp_prop;
        }
        total_ll += nl_logsumexp(lw, M_IS) - log((double)M_IS);
        if ((i & 15) == 15) {
            PutRNGstate();
            R_CheckUserInterrupt();
            GetRNGstate();
        }
    }
    return total_ll;
}

SEXP C_qrmixed_saem_nlmm(SEXP s_y, SEXP s_x, SEXP s_covar, SEXP s_nc,
                         SEXP s_starts, SEXP s_ni,
                         SEXP s_bc, SEXP s_jbeta, SEXP s_jb,
                         SEXP s_k, SEXP s_q,
                         SEXP s_p, SEXP s_fam, SEXP s_cov_struct,
                         SEXP s_nu_init, SEXP s_est_nu, SEXP s_nu_grid,
                         SEXP s_beta_init, SEXP s_sigma_init, SEXP s_Psi_init,
                         SEXP s_max_iter, SEXP s_m, SEXP s_c, SEXP s_gn_steps,
                         SEXP s_lm_damping, SEXP s_tol_rel, SEXP s_M_IS) {
    const int N = LENGTH(s_y);
    const int n = LENGTH(s_ni);
    const int k = Rf_asInteger(s_k);
    const int q = Rf_asInteger(s_q);
    const int nc = Rf_asInteger(s_nc);
    const int max_iter = Rf_asInteger(s_max_iter);
    const int m = Rf_asInteger(s_m);
    const int gn_steps = Rf_asInteger(s_gn_steps);
    const int M_IS = Rf_asInteger(s_M_IS);
    const double p = Rf_asReal(s_p);
    const int fam = Rf_asInteger(s_fam);
    const int cov_struct = Rf_asInteger(s_cov_struct);
    const int est_nu = Rf_asLogical(s_est_nu);
    const double c_frac = Rf_asReal(s_c);
    const double lm_damp = Rf_asReal(s_lm_damping);
    const double tol_rel = Rf_asReal(s_tol_rel);
    const int G = LENGTH(s_nu_grid);

    const double *y = REAL(s_y);
    const double *x = REAL(s_x);
    const double *covar = (nc > 0) ? REAL(s_covar) : NULL;
    const int *starts = INTEGER(s_starts);
    const int *ni = INTEGER(s_ni);
    const double *nu_grid = REAL(s_nu_grid);

    qr_bc_t bc;
    qr_jac_bc_t jbeta_bc, jb_bc;
    unpack_bc(s_bc, &bc);
    unpack_jbc(s_jbeta, k, &jbeta_bc);
    unpack_jbc(s_jb, q, &jb_bc);

    int max_ni = 1;
    for (int i = 0; i < n; ++i) if (ni[i] > max_ni) max_ni = ni[i];

    const int n_alpha = qr_cov_n_params(q, cov_struct);
    const int npar = k + 1 + n_alpha + (est_nu ? 1 : 0);
    const double inv_m = 1.0 / (double)m;
    const int m_nu = (m < 2) ? m : 2;
    const int nu_ell_start = m - m_nu;
    const int K1 = (int)floor(c_frac * (double)max_iter + 0.5);

    int nprot = 0;
    SEXP s_beta_out = Rf_protect(Rf_allocVector(REALSXP, k)); ++nprot;
    SEXP s_Psi_out  = Rf_protect(Rf_allocMatrix(REALSXP, q, q)); ++nprot;
    SEXP s_score_i  = Rf_protect(Rf_allocMatrix(REALSXP, n, npar)); ++nprot;
    SEXP s_ranef    = Rf_protect(Rf_allocMatrix(REALSXP, n, q)); ++nprot;
    SEXP s_rcov     = Rf_protect(Rf_allocVector(REALSXP, (R_xlen_t)n * q * q)); ++nprot;
    SEXP s_weights  = Rf_protect(Rf_allocVector(REALSXP, N)); ++nprot;
    SEXP s_hbeta    = Rf_protect(Rf_allocMatrix(REALSXP, max_iter, k)); ++nprot;
    SEXP s_hsig     = Rf_protect(Rf_allocVector(REALSXP, max_iter)); ++nprot;
    SEXP s_hnu      = Rf_protect(Rf_allocVector(REALSXP, max_iter)); ++nprot;
    SEXP s_halpha   = Rf_protect(Rf_allocMatrix(REALSXP, max_iter, n_alpha)); ++nprot;

    /* Scratch allocations */
    double *beta      = (double *)R_alloc((size_t)k, sizeof(double));
    double *beta_new  = (double *)R_alloc((size_t)k, sizeof(double));
    double *Psi       = (double *)R_alloc((size_t)(q * q), sizeof(double));
    double *Psi_prev  = (double *)R_alloc((size_t)(q * q), sizeof(double));
    double *Psi_new   = (double *)R_alloc((size_t)(q * q), sizeof(double));
    double *Psi_inv   = (double *)R_alloc((size_t)(q * q), sizeof(double));

    double *A_sa  = (double *)R_alloc((size_t)(k * k), sizeof(double));
    double *c1_sa = (double *)R_alloc((size_t)k, sizeof(double));
    double *c2_sa = (double *)R_alloc((size_t)k, sizeof(double));
    double *A_mc  = (double *)R_alloc((size_t)(k * k), sizeof(double));
    double *c1_mc = (double *)R_alloc((size_t)k, sizeof(double));
    double *c2_mc = (double *)R_alloc((size_t)k, sizeof(double));
    double *A_d   = (double *)R_alloc((size_t)(k * k), sizeof(double));
    double *Lk    = (double *)R_alloc((size_t)(k * k), sizeof(double));
    double *rhs_k = (double *)R_alloc((size_t)k, sizeof(double));
    double *tmp_k = (double *)R_alloc((size_t)k, sizeof(double));

    double *s1_sa = (double *)R_alloc((size_t)N, sizeof(double));
    double *s3_sa = (double *)R_alloc((size_t)(n * q), sizeof(double));
    double *s4_sa = (double *)R_alloc((size_t)(n * q * q), sizeof(double));
    double *s1_mc = (double *)R_alloc((size_t)N, sizeof(double));
    double *s3_mc = (double *)R_alloc((size_t)(n * q), sizeof(double));
    double *s4_mc = (double *)R_alloc((size_t)(n * q * q), sizeof(double));

    double *b_cur   = (double *)R_alloc((size_t)(n * q), sizeof(double));
    double *b_draws = (double *)R_alloc((size_t)(m * n * q), sizeof(double));
    double *om_draws= (double *)R_alloc((size_t)(m * N), sizeof(double));
    double *mu_nu   = (double *)R_alloc((size_t)(m_nu * N), sizeof(double));

    double *score_acc = (double *)R_alloc((size_t)(n * npar), sizeof(double));
    double *score_mc  = (double *)R_alloc((size_t)(n * npar), sizeof(double));

    double *g_cur   = (double *)R_alloc((size_t)max_ni, sizeof(double));
    double *g_prop  = (double *)R_alloc((size_t)max_ni, sizeof(double));
    double *g_m     = (double *)R_alloc((size_t)max_ni, sizeof(double));
    double *u_buf   = (double *)R_alloc((size_t)max_ni, sizeof(double));
    double *inv_u   = (double *)R_alloc((size_t)max_ni, sizeof(double));
    double *Jb_mat  = (double *)R_alloc((size_t)(max_ni * q), sizeof(double));
    double *Jbt_mat = (double *)R_alloc((size_t)(max_ni * k), sizeof(double));
    double *covi    = (nc > 0) ? (double *)R_alloc((size_t)(max_ni * nc), sizeof(double)) : NULL;

    double *b_mode = (double *)R_alloc((size_t)q, sizeof(double));
    double *L_prior = (double *)R_alloc((size_t)(q * q), sizeof(double));
    double *b_prop = (double *)R_alloc((size_t)q, sizeof(double));
    double *grad_q = (double *)R_alloc((size_t)q, sizeof(double));
    double *step_q = (double *)R_alloc((size_t)q, sizeof(double));
    double *H_q    = (double *)R_alloc((size_t)(q * q), sizeof(double));
    double *L_H    = (double *)R_alloc((size_t)(q * q), sizeof(double));
    double *z_std  = (double *)R_alloc((size_t)q, sizeof(double));
    double *d_prop = (double *)R_alloc((size_t)q, sizeof(double));
    double *diff_q = (double *)R_alloc((size_t)q, sizeof(double));
    double *tmp_q  = (double *)R_alloc((size_t)q, sizeof(double));
    double *tmp_q2 = (double *)R_alloc((size_t)q, sizeof(double));
    double *S4_bar = (double *)R_alloc((size_t)(q * q), sizeof(double));
    double *tr_D   = (double *)R_alloc((size_t)n_alpha, sizeof(double));
    double *qd_D   = (double *)R_alloc((size_t)n_alpha, sizeof(double));
    double *alpha_old = (double *)R_alloc((size_t)n_alpha, sizeof(double));
    double *alpha_new = (double *)R_alloc((size_t)n_alpha, sizeof(double));

    double *Q_nu     = (double *)R_alloc((size_t)G, sizeof(double));
    double *vt_grid  = (double *)R_alloc((size_t)G, sizeof(double));
    double *log_grid = (double *)R_alloc((size_t)G, sizeof(double));
    double *vt_c2    = (double *)R_alloc((size_t)G, sizeof(double));
    double *sp_x     = (double *)R_alloc((size_t)G, sizeof(double));
    double *sp_c2    = (double *)R_alloc((size_t)G, sizeof(double));
    double *sp_work  = (double *)R_alloc((size_t)(4 * G + 4), sizeof(double));

    double *ranef_row = (double *)R_alloc((size_t)(n * q), sizeof(double));
    double *rcov_row  = (double *)R_alloc((size_t)(n * q * q), sizeof(double));
    int    *px_r     = (int *)R_alloc((size_t)k, sizeof(int));
    int    *px_j     = (int *)R_alloc((size_t)k, sizeof(int));
    double *px_W     = (double *)R_alloc((size_t)(n * k), sizeof(double));
    double *px_WtW   = (double *)R_alloc((size_t)(k * k), sizeof(double));
    double *px_gam   = (double *)R_alloc((size_t)k, sizeof(double));
    double *px_work  = (double *)R_alloc((size_t)(2 * k * k + 2 * k), sizeof(double));
    double *px_delta = (double *)R_alloc((size_t)(n * q), sizeof(double));
    int     px_n     = 0;
    double *b_probe    = (double *)R_alloc((size_t)k, sizeof(double));
    double *r_probe    = (double *)R_alloc((size_t)q, sizeof(double));

    /* Pre-slice covariates into contiguous column-major per-subject blocks? Keep simple copy per subject */
    for (int r = 0; r < k; ++r) beta[r] = REAL(s_beta_init)[r];
    double sigma = Rf_asReal(s_sigma_init);
    double nu = Rf_asReal(s_nu_init);
    for (int a = 0; a < q; ++a) {
        for (int b = 0; b < q; ++b) Psi[a * q + b] = REAL(s_Psi_init)[a + b * q];
    }
    qr_project_cov(Psi, Psi_new, q, cov_struct, 1e-8);
    memcpy(Psi, Psi_new, (size_t)(q * q) * sizeof(double));

    /* PX-EM re-centering: find the fixed effects j that enter only through
       b_ir + w_i beta_j, i.e. dg/dbeta_j = w_i dg/db_ir with a subject-level w_i
       that is the same at two probe points. */
    for (int j = 0; j < k; ++j) {
        for (int r = 0; r < q; ++r) {
            int ok_pair = 1;
            double w_max = 0.0;
            for (int pt = 0; pt < 2 && ok_pair; ++pt) {
                for (int a = 0; a < k; ++a) b_probe[a] = beta[a] + (pt == 1 ? 0.03 * (1.0 + 0.1 * a) : 0.0);
                for (int a = 0; a < q; ++a) r_probe[a] = (pt == 1 ? 0.05 * (1.0 + 0.3 * a) : 0.0);
                for (int i = 0; i < n && ok_pair; ++i) {
                    int s0 = starts[i], m_i = ni[i], t_max = 0;
                    double v_max = 0.0;
                    for (int c = 0; c < nc; ++c) {
                        for (int t = 0; t < m_i; ++t) covi[t + c * m_i] = covar[(s0 + t) + c * N];
                    }
                    qr_eval_jac_subj(&jb_bc, x + s0, m_i, covi, nc, b_probe, k, r_probe, q, Jb_mat);
                    qr_eval_jac_subj(&jbeta_bc, x + s0, m_i, covi, nc, b_probe, k, r_probe, q, Jbt_mat);
                    for (int t = 0; t < m_i; ++t) {
                        double v = Jb_mat[t * q + r];
                        if (!R_FINITE(v) || !R_FINITE(Jbt_mat[t * k + j])) { ok_pair = 0; break; }
                        if (fabs(v) > v_max) { v_max = fabs(v); t_max = t; }
                    }
                    if (!ok_pair || v_max < 1e-12) { ok_pair = 0; break; }
                    double w = Jbt_mat[t_max * k + j] / Jb_mat[t_max * q + r];
                    for (int t = 0; t < m_i; ++t) {
                        double v_j = Jbt_mat[t * k + j];
                        if (fabs(v_j - w * Jb_mat[t * q + r]) > 1e-8 * (1.0 + fabs(v_j))) { ok_pair = 0; break; }
                    }
                    if (pt == 0) {
                        px_W[i * k + px_n] = w;
                    } else if (fabs(w - px_W[i * k + px_n]) > 1e-8 * (1.0 + fabs(w))) {
                        ok_pair = 0;
                    }
                    if (fabs(w) > w_max) w_max = fabs(w);
                }
            }
            if (ok_pair && w_max > 1e-12) {
                px_r[px_n] = r;
                px_j[px_n] = j;
                ++px_n;
                break;
            }
        }
    }
    qr_px_gram(px_W, n, k, px_n, px_WtW);

    memset(A_sa, 0, (size_t)(k * k) * sizeof(double));
    memset(c1_sa, 0, (size_t)k * sizeof(double));
    memset(c2_sa, 0, (size_t)k * sizeof(double));
    double S1_sa = 0.0, S2_sa = 0.0;
    memset(s1_sa, 0, (size_t)N * sizeof(double));
    memset(s3_sa, 0, (size_t)(n * q) * sizeof(double));
    memset(s4_sa, 0, (size_t)(n * q * q) * sizeof(double));
    memset(b_cur, 0, (size_t)(n * q) * sizeof(double));
    memset(score_acc, 0, (size_t)(n * npar) * sizeof(double));
    memset(Q_nu, 0, (size_t)G * sizeof(double));

    if (est_nu && G >= 2) {
        for (int g = 0; g < G; ++g) {
            log_grid[g] = log(nu_grid[g]);
            vt_grid[g] = qr_vartheta_p(fam, p, nu_grid[g]);
        }
        qr_spline_build(G, log_grid, vt_grid, vt_c2, sp_work);
    } else {
        vt_grid[0] = qr_vartheta_p(fam, p, nu);
    }

    int n_acc = 0, n_prop = 0, consec = 0, converged = 0, n_iter = max_iter;
    int nu_p2_cnt = 0;
    qr_gig_inv_cache_t gig_ctx;

    GetRNGstate();
    for (int it = 1; it <= max_iter; ++it) {
        double delta = (it <= K1) ? 1.0 : 1.0 / (double)(it - K1);
        int compute_score = (it >= K1);
        int do_nu = est_nu && ((it == 3) || (it < K1 && (it % 6 == 0)) ||
                               (it == K1) || (it > K1 && ((it - K1) % 4 == 0)));

        double vt = (est_nu && G >= 2 && nu >= nu_grid[0] && nu <= nu_grid[G - 1])
                    ? qr_spline_eval(G, log_grid, vt_grid, vt_c2, log(nu))
                    : qr_vartheta_p(fam, p, nu);
        double lam, chi, psi;
        qr_gig_prior(fam, nu, &lam, &chi, &psi);
        double lam_post = lam - 0.5;
        double psi_post = psi + vt * vt;
        qr_gig_inv_cache_init(&gig_ctx, lam_post, psi_post);

        double inv_sig = 1.0 / sigma;
        double inv_sig2 = inv_sig * inv_sig;
        double sig_vt = sigma * vt;

        memcpy(Psi_prev, Psi, (size_t)(q * q) * sizeof(double));
        qr_inv_spd(Psi, Psi_inv, q, L_H, tmp_q, tmp_q2, 1e-10);
        if (compute_score) {
            qr_cov_deriv_trace_quad(Psi_inv, tmp_q, q, cov_struct, tr_D, NULL, tmp_q2);
        }

        memset(A_mc, 0, (size_t)(k * k) * sizeof(double));
        memset(c1_mc, 0, (size_t)k * sizeof(double));
        memset(c2_mc, 0, (size_t)k * sizeof(double));
        memset(s1_mc, 0, (size_t)N * sizeof(double));
        memset(s3_mc, 0, (size_t)(n * q) * sizeof(double));
        memset(s4_mc, 0, (size_t)(n * q * q) * sizeof(double));
        if (compute_score) memset(score_mc, 0, (size_t)(n * npar) * sizeof(double));

        qr_chol(Psi, L_prior, q, 1e-12);
        for (int i = 0; i < n; ++i) {
            int s0 = starts[i], m_i = ni[i];
            if (nc > 0) {
                for (int c = 0; c < nc; ++c) {
                    for (int j = 0; j < m_i; ++j) covi[j + c * m_i] = covar[(s0 + j) + c * N];
                }
            }
            double *bi = b_cur + i * q;

            /* (0) Global move on p(b_i | y_i), with u_i integrated out: independence MH
               with the prior N(0, Psi) as proposal, so the ratio is the likelihood ratio.
               It lets a subject leave a minor mode in which the local proposal is trapped. */
            for (int r = 0; r < q; ++r) z_std[r] = norm_rand();
            for (int r = 0; r < q; ++r) {
                b_prop[r] = 0.0;
                for (int c = 0; c <= r; ++c) b_prop[r] += L_prior[r * q + c] * z_std[c];
            }
            qr_eval_bc_subj(&bc, x + s0, m_i, covi, nc, beta, k, bi, q, g_cur);
            qr_eval_bc_subj(&bc, x + s0, m_i, covi, nc, beta, k, b_prop, q, g_prop);
            double lr_glob = 0.0;
            for (int j = 0; j < m_i; ++j) {
                if (!R_FINITE(g_prop[j])) { lr_glob = R_NegInf; break; }
                lr_glob += qr_logpdf_zgh(y[s0 + j], g_prop[j], sigma, p, fam, nu, vt) -
                           qr_logpdf_zgh(y[s0 + j], g_cur[j], sigma, p, fam, nu, vt);
            }
            if (log(fmax(unif_rand(), 1e-300)) < lr_glob) memcpy(bi, b_prop, (size_t)q * sizeof(double));

            for (int ell = 0; ell < m; ++ell) {
                /* (i) Draw u_ij | y_ij, b_i */
                qr_eval_bc_subj(&bc, x + s0, m_i, covi, nc, beta, k, bi, q, g_cur);
                for (int j = 0; j < m_i; ++j) {
                    double e = y[s0 + j] - g_cur[j];
                    double u = qr_rgig_one(lam_post, chi + e * e * inv_sig2, psi_post);
                    if (!R_FINITE(u) || u < 1e-18) u = 1e-18;
                    u_buf[j] = u;
                    inv_u[j] = 1.0 / u;
                }

                /* (ii) Gauss-Newton mode & precision */
                memcpy(b_mode, bi, (size_t)q * sizeof(double));
                for (int gn = 0; gn < gn_steps; ++gn) {
                    qr_eval_bc_subj(&bc, x + s0, m_i, covi, nc, beta, k, b_mode, q, g_m);
                    qr_eval_jac_subj(&jb_bc, x + s0, m_i, covi, nc, beta, k, b_mode, q, Jb_mat);
                    memcpy(H_q, Psi_inv, (size_t)(q * q) * sizeof(double));
                    for (int r = 0; r < q; ++r) {
                        double pb = 0.0;
                        for (int c = 0; c < q; ++c) pb += Psi_inv[r * q + c] * b_mode[c];
                        grad_q[r] = -pb;
                    }
                    for (int j = 0; j < m_i; ++j) {
                        double w = inv_u[j] * inv_sig2;
                        double rm = y[s0 + j] - g_m[j] - sig_vt * u_buf[j];
                        if (!R_FINITE(rm)) continue;
                        for (int r = 0; r < q; ++r) {
                            double jr = Jb_mat[j * q + r];
                            if (!R_FINITE(jr)) continue;
                            grad_q[r] += w * jr * rm;
                            for (int c = r; c < q; ++c) {
                                double jc = Jb_mat[j * q + c];
                                if (R_FINITE(jc)) H_q[r * q + c] += w * jr * jc;
                            }
                        }
                    }
                    for (int r = 0; r < q; ++r) {
                        for (int c = 0; c < r; ++c) H_q[r * q + c] = H_q[c * q + r];
                        H_q[r * q + r] += 1e-8;
                    }
                    qr_solve_spd(H_q, grad_q, step_q, q, L_H, tmp_q, 1e-8);
                    double sn2 = 0.0;
                    for (int r = 0; r < q; ++r) sn2 += step_q[r] * step_q[r];
                    double sn = sqrt(sn2);
                    if (!R_FINITE(sn)) break;
                    double sc = (sn > 10.0) ? (10.0 / sn) : 1.0;
                    for (int r = 0; r < q; ++r) b_mode[r] += sc * step_q[r];
                    if (sn < 1e-4) break;
                }

                /* Final precision at mode */
                qr_eval_jac_subj(&jb_bc, x + s0, m_i, covi, nc, beta, k, b_mode, q, Jb_mat);
                memcpy(H_q, Psi_inv, (size_t)(q * q) * sizeof(double));
                for (int j = 0; j < m_i; ++j) {
                    double w = inv_u[j] * inv_sig2;
                    for (int r = 0; r < q; ++r) {
                        double jr = Jb_mat[j * q + r];
                        if (!R_FINITE(jr)) continue;
                        for (int c = r; c < q; ++c) {
                            double jc = Jb_mat[j * q + c];
                            if (R_FINITE(jc)) H_q[r * q + c] += w * jr * jc;
                        }
                    }
                }
                for (int r = 0; r < q; ++r) {
                    for (int c = 0; c < r; ++c) H_q[r * q + c] = H_q[c * q + r];
                    H_q[r * q + r] += 1e-8;
                }
                qr_chol(H_q, L_H, q, 1e-8);
                double z2 = 0.0;
                for (int r = 0; r < q; ++r) {
                    z_std[r] = norm_rand();
                    z2 += z_std[r] * z_std[r];
                }
                qr_solve_Lt(L_H, z_std, d_prop, q);
                for (int r = 0; r < q; ++r) b_prop[r] = b_mode[r] + d_prop[r];

                /* (iii) Valid independence MH retaining rejections */
                qr_eval_bc_subj(&bc, x + s0, m_i, covi, nc, beta, k, b_prop, q, g_prop);
                double lp_prop = 0.0, lp_cur = 0.0;
                int ok_prop = 1;
                for (int j = 0; j < m_i; ++j) {
                    if (!R_FINITE(g_prop[j])) { ok_prop = 0; break; }
                    double rp = y[s0 + j] - g_prop[j] - sig_vt * u_buf[j];
                    double rc = y[s0 + j] - g_cur[j] - sig_vt * u_buf[j];
                    lp_prop += inv_u[j] * rp * rp;
                    lp_cur  += inv_u[j] * rc * rc;
                }
                double pq_prop = 0.0, pq_cur = 0.0, lq_cur = 0.0;
                for (int r = 0; r < q; ++r) diff_q[r] = bi[r] - b_mode[r];
                for (int r = 0; r < q; ++r) {
                    for (int c = 0; c < q; ++c) {
                        pq_prop += b_prop[r] * Psi_inv[r * q + c] * b_prop[c];
                        pq_cur  += bi[r] * Psi_inv[r * q + c] * bi[c];
                        lq_cur  += diff_q[r] * H_q[r * q + c] * diff_q[c];
                    }
                }
                lp_prop = -0.5 * inv_sig2 * lp_prop - 0.5 * pq_prop;
                lp_cur  = -0.5 * inv_sig2 * lp_cur  - 0.5 * pq_cur;
                double lq_prop = -0.5 * z2;
                lq_cur *= -0.5;
                ++n_prop;
                double lu = log(fmax(unif_rand(), 1e-300));
                if (ok_prop && R_FINITE(lp_prop) &&
                    lu < (lp_prop + lq_cur) - (lp_cur + lq_prop)) {
                    memcpy(bi, b_prop, (size_t)q * sizeof(double));
                    memcpy(g_cur, g_prop, (size_t)m_i * sizeof(double));
                    ++n_acc;
                }

                /* (iv) Rao-Blackwellized weights & linearized normal equations */
                memcpy(b_draws + (ell * n + i) * q, bi, (size_t)q * sizeof(double));
                qr_eval_jac_subj(&jbeta_bc, x + s0, m_i, covi, nc, beta, k, bi, q, Jbt_mat);
                double ee_w = 0.0, e_sum = 0.0;
                for (int j = 0; j < m_i; ++j) {
                    int idx = s0 + j;
                    double e_new = y[idx] - g_cur[j];
                    double om = qr_gig_inv_eval(&gig_ctx, chi + e_new * e_new * inv_sig2);
                    if (!R_FINITE(om) || om > 1e12) om = 1e12;
                    om_draws[ell * N + idx] = om;
                    s1_mc[idx] += om;

                    double jbb = 0.0;
                    for (int r = 0; r < k; ++r) jbb += Jbt_mat[j * k + r] * beta[r];
                    double y_tilde = e_new + jbb;
                    double we_m = inv_sig2 * om * e_new - inv_sig * vt;
                    for (int r = 0; r < k; ++r) {
                        double jr = Jbt_mat[j * k + r];
                        c1_mc[r] += om * jr * y_tilde;
                        c2_mc[r] += jr;
                        for (int c = r; c < k; ++c) A_mc[r * k + c] += om * jr * Jbt_mat[j * k + c];
                        if (compute_score) score_mc[i * npar + r] += jr * we_m;
                    }
                    if (compute_score) {
                        ee_w += om * e_new * e_new;
                        e_sum += e_new;
                    }
                }
                for (int r = 0; r < q; ++r) {
                    s3_mc[i * q + r] += bi[r];
                    for (int c = 0; c < q; ++c) s4_mc[(i * q + r) * q + c] += bi[r] * bi[c];
                }
                if (compute_score) {
                    score_mc[i * npar + k] += -(double)m_i * inv_sig +
                        inv_sig2 * inv_sig * ee_w - inv_sig2 * vt * e_sum;
                    qr_cov_deriv_trace_quad(Psi_inv, bi, q, cov_struct, NULL, qd_D, tmp_q2);
                    for (int r = 0; r < n_alpha; ++r) {
                        score_mc[i * npar + k + 1 + r] += -0.5 * tr_D[r] + 0.5 * qd_D[r];
                    }
                }
            }
        }
        for (int r = 0; r < k; ++r) {
            for (int c = 0; c < r; ++c) A_mc[r * k + c] = A_mc[c * k + r];
        }

        /* SA updates */
        for (int a = 0; a < k * k; ++a) A_sa[a] += delta * (A_mc[a] * inv_m - A_sa[a]);
        for (int r = 0; r < k; ++r) {
            c1_sa[r] += delta * (c1_mc[r] * inv_m - c1_sa[r]);
            c2_sa[r] += delta * (c2_mc[r] * inv_m - c2_sa[r]);
        }
        for (int idx = 0; idx < N; ++idx) s1_sa[idx] += delta * (s1_mc[idx] * inv_m - s1_sa[idx]);
        for (int a = 0; a < n * q; ++a) s3_sa[a] += delta * (s3_mc[a] * inv_m - s3_sa[a]);
        for (int a = 0; a < n * q * q; ++a) s4_sa[a] += delta * (s4_mc[a] * inv_m - s4_sa[a]);

        /* M-step (i): exact linearized normal equations */
        for (int a = 0; a < k * k; ++a) A_d[a] = A_sa[a];
        for (int r = 0; r < k; ++r) {
            A_d[r * k + r] += lm_damp;
            rhs_k[r] = c1_sa[r] - sig_vt * c2_sa[r];
        }
        qr_solve_spd(A_d, rhs_k, beta_new, k, Lk, tmp_k, 1e-10);

        /* M-step (ii): closed-form quadratic root for sigma at beta_new */
        double S1_mc = 0.0, S2_mc = 0.0;
        for (int i = 0; i < n; ++i) {
            int s0 = starts[i], m_i = ni[i];
            if (nc > 0) {
                for (int c = 0; c < nc; ++c) {
                    for (int j = 0; j < m_i; ++j) covi[j + c * m_i] = covar[(s0 + j) + c * N];
                }
            }
            for (int ell = 0; ell < m; ++ell) {
                const double *bd = b_draws + (ell * n + i) * q;
                qr_eval_bc_subj(&bc, x + s0, m_i, covi, nc, beta_new, k, bd, q, g_m);
                for (int j = 0; j < m_i; ++j) {
                    int idx = s0 + j;
                    double ee = y[idx] - g_m[j];
                    S1_mc += ee;
                    S2_mc += om_draws[ell * N + idx] * ee * ee;
                    if (do_nu && ell >= nu_ell_start) {
                        mu_nu[(ell - nu_ell_start) * N + idx] = g_m[j];
                    }
                }
            }
        }
        S1_sa += delta * (S1_mc * inv_m - S1_sa);
        S2_sa += delta * (S2_mc * inv_m - S2_sa);
        double S2_pos = (S2_sa > 1e-12) ? S2_sa : 1e-12;
        double sigma_new = (-vt * S1_sa + sqrt(fmax((vt * S1_sa) * (vt * S1_sa) +
                           4.0 * (double)N * S2_pos, 0.0))) / (2.0 * (double)N);
        if (sigma_new < 1e-6) sigma_new = 1e-6;

        /* PX-EM re-centering. g and its Jacobian are unchanged by the shift
           (beta + gamma, b_i - A_i gamma), and so are the residuals, omega, A, c2, S1
           and S2; c1 = sum omega J (e + J beta) moves by A gamma. Re-expressing the
           averaged statistics exactly lets Phase-2 averaging act on the re-centered
           fixed effects too. */
        if (px_n > 0 && qr_px_shift(Psi_inv, s3_sa, px_W, px_WtW, px_r, n, q, k, px_n,
                                    px_gam, px_delta, px_work)) {
            for (int a = 0; a < px_n; ++a) {
                beta_new[px_j[a]] += px_gam[a];
                for (int r = 0; r < k; ++r) c1_sa[r] += A_sa[r * k + px_j[a]] * px_gam[a];
            }
            for (int i = 0; i < n; ++i) {
                const double *dl = px_delta + i * q;
                for (int r = 0; r < q; ++r) b_cur[i * q + r] -= dl[r];
                qr_shift_moments(s3_sa + i * q, s4_sa + i * q * q, dl, q);
            }
        }

        /* M-step (iii): Proposition 4 covariance projection + variance floor */
        memset(S4_bar, 0, (size_t)(q * q) * sizeof(double));
        for (int i = 0; i < n; ++i) {
            for (int a = 0; a < q * q; ++a) S4_bar[a] += s4_sa[i * q * q + a];
        }
        for (int a = 0; a < q * q; ++a) S4_bar[a] /= (double)n;
        qr_project_cov(S4_bar, Psi_new, q, cov_struct, 1e-8);
        if (it <= K1 / 2) {
            for (int r = 0; r < q; ++r) tmp_q[r] = sqrt(fmax(Psi_new[r * q + r], 1e-12));
            for (int r = 0; r < q; ++r) {
                double floor_d = fmax(Psi_new[r * q + r], 0.90 * Psi_prev[r * q + r]);
                tmp_q2[r] = sqrt(fmax(floor_d, 1e-12));
            }
            for (int r = 0; r < q; ++r) {
                for (int c = 0; c < q; ++c) {
                    S4_bar[r * q + c] = (Psi_new[r * q + c] / (tmp_q[r] * tmp_q[c])) *
                                        (tmp_q2[r] * tmp_q2[c]);
                }
            }
            qr_project_cov(S4_bar, Psi_new, q, cov_struct, 1e-8);
        }

        /* M-step (iv): thinned spline-grid shape update */
        double nu_new = nu;
        if (do_nu && G >= 2) {
            double delta_nu;
            if (it <= K1) {
                delta_nu = 1.0;
            } else {
                ++nu_p2_cnt;
                delta_nu = 1.0 / (double)nu_p2_cnt;
            }
            double inv_mnu = 1.0 / (double)m_nu;
            for (int g = 0; g < G; ++g) {
                double qg = 0.0, vtg = vt_grid[g], nug = nu_grid[g];
                for (int s = 0; s < m_nu; ++s) {
                    const double *mu_s = mu_nu + s * N;
                    for (int idx = 0; idx < N; ++idx) {
                        qg += qr_logpdf_zgh(y[idx], mu_s[idx], sigma_new, p, fam, nug, vtg);
                    }
                }
                Q_nu[g] += delta_nu * (qg * inv_mnu - Q_nu[g]);
            }
            nu_new = qr_maximize_spline_grid(nu_grid, Q_nu, G, sp_x, sp_c2, sp_work);

            if (compute_score) {
                double h_nu = fmax(1e-4 * nu_new, 1e-5);
                double nu_p = nu_new + h_nu;
                double nu_m = fmax(nu_new - h_nu, 1e-4);
                double vt_p = (nu_p <= nu_grid[G - 1])
                              ? qr_spline_eval(G, log_grid, vt_grid, vt_c2, log(nu_p))
                              : qr_vartheta_p(fam, p, nu_p);
                double vt_m = (nu_m >= nu_grid[0])
                              ? qr_spline_eval(G, log_grid, vt_grid, vt_c2, log(nu_m))
                              : qr_vartheta_p(fam, p, nu_m);
                double denom = nu_p - nu_m;
                for (int i = 0; i < n; ++i) {
                    int s0 = starts[i], m_i = ni[i];
                    double ds = 0.0;
                    for (int s = 0; s < m_nu; ++s) {
                        const double *mu_s = mu_nu + s * N;
                        for (int j = 0; j < m_i; ++j) {
                            int idx = s0 + j;
                            ds += (qr_logpdf_zgh(y[idx], mu_s[idx], sigma_new, p, fam, nu_p, vt_p) -
                                   qr_logpdf_zgh(y[idx], mu_s[idx], sigma_new, p, fam, nu_m, vt_m)) / denom;
                        }
                    }
                    double *sc_nu = &score_acc[i * npar + (npar - 1)];
                    *sc_nu += delta_nu * (ds * inv_mnu - *sc_nu);
                }
            }
        }

        if (compute_score) {
            int n_base = est_nu ? (npar - 1) : npar;
            for (int i = 0; i < n; ++i) {
                for (int r = 0; r < n_base; ++r) {
                    double *dst = &score_acc[i * npar + r];
                    *dst += delta * (score_mc[i * npar + r] * inv_m - *dst);
                }
            }
        }

        qr_pack_cov_alpha(Psi, q, cov_struct, alpha_old);
        qr_pack_cov_alpha(Psi_new, q, cov_struct, alpha_new);
        double rel_chg = 0.0;
        for (int r = 0; r < k; ++r) {
            double v = fabs(beta_new[r] - beta[r]) / (fabs(beta[r]) + 1e-3);
            if (v > rel_chg) rel_chg = v;
        }
        double vs = fabs(sigma_new - sigma) / (fabs(sigma) + 1e-3);
        if (vs > rel_chg) rel_chg = vs;
        for (int r = 0; r < n_alpha; ++r) {
            double va = fabs(alpha_new[r] - alpha_old[r]) / (fabs(alpha_old[r]) + 1e-3);
            if (va > rel_chg) rel_chg = va;
        }
        if (est_nu) {
            double vn = fabs(nu_new - nu) / (fabs(nu) + 1e-3);
            if (vn > rel_chg) rel_chg = vn;
        }

        memcpy(beta, beta_new, (size_t)k * sizeof(double));
        sigma = sigma_new;
        memcpy(Psi, Psi_new, (size_t)(q * q) * sizeof(double));
        nu = nu_new;

        for (int r = 0; r < k; ++r) REAL(s_hbeta)[(it - 1) + r * max_iter] = beta[r];
        REAL(s_hsig)[it - 1] = sigma;
        REAL(s_hnu)[it - 1] = nu;
        for (int r = 0; r < n_alpha; ++r) REAL(s_halpha)[(it - 1) + r * max_iter] = alpha_new[r];

        if (it > K1 + 30) {
            if (rel_chg < tol_rel) {
                if (++consec >= 3) {
                    converged = 1;
                    n_iter = it;
                    break;
                }
            } else {
                consec = 0;
            }
        }
        if ((it & 15) == 0) {
            PutRNGstate();
            R_CheckUserInterrupt();
            GetRNGstate();
        }
    }

    for (int i = 0; i < n; ++i) {
        for (int r = 0; r < q; ++r) ranef_row[i * q + r] = s3_sa[i * q + r];
        for (int r = 0; r < q; ++r) {
            for (int c = 0; c < q; ++c) {
                rcov_row[(i * q + r) * q + c] =
                    s4_sa[(i * q + r) * q + c] - s3_sa[i * q + r] * s3_sa[i * q + c];
            }
        }
        qr_project_cov(rcov_row + i * q * q, rcov_row + i * q * q, q, COV_SYMM, 1e-6);
    }

    double vt_fin = qr_vartheta_p(fam, p, nu);
    double ll = nlmm_loglik_is(y, x, covar, nc, starts, ni, n, N, &bc, k, q,
                               beta, sigma, p, fam, nu, vt_fin, Psi,
                               ranef_row, rcov_row, max_ni, M_IS, 5.0);
    PutRNGstate();

    for (int r = 0; r < k; ++r) REAL(s_beta_out)[r] = beta[r];
    for (int a = 0; a < q; ++a) {
        for (int b = 0; b < q; ++b) REAL(s_Psi_out)[a + b * q] = Psi[a * q + b];
    }
    for (int i = 0; i < n; ++i) {
        for (int r = 0; r < npar; ++r) REAL(s_score_i)[i + r * n] = score_acc[i * npar + r];
        for (int r = 0; r < q; ++r) REAL(s_ranef)[i + r * n] = ranef_row[i * q + r];
        for (int a = 0; a < q; ++a) {
            for (int b = 0; b < q; ++b) {
                REAL(s_rcov)[i + (a + b * q) * n] = rcov_row[(i * q + a) * q + b];
            }
        }
    }
    memcpy(REAL(s_weights), s1_sa, (size_t)N * sizeof(double));
    double accept_rate = (n_prop > 0) ? (double)n_acc / (double)n_prop : 1.0;

    const char *names[] = {
        "beta", "sigma", "Psi", "nu", "loglik", "score_i",
        "ranef", "ranef_cov", "weights", "n_iter", "converged",
        "accept_rate", "hist_beta", "hist_sigma", "hist_nu", "hist_alpha", ""
    };
    SEXP res = Rf_protect(Rf_mkNamed(VECSXP, names)); ++nprot;
    SET_VECTOR_ELT(res, 0, s_beta_out);
    SET_VECTOR_ELT(res, 1, Rf_ScalarReal(sigma));
    SET_VECTOR_ELT(res, 2, s_Psi_out);
    SET_VECTOR_ELT(res, 3, Rf_ScalarReal(nu));
    SET_VECTOR_ELT(res, 4, Rf_ScalarReal(ll));
    SET_VECTOR_ELT(res, 5, s_score_i);
    SET_VECTOR_ELT(res, 6, s_ranef);
    SET_VECTOR_ELT(res, 7, s_rcov);
    SET_VECTOR_ELT(res, 8, s_weights);
    SET_VECTOR_ELT(res, 9, Rf_ScalarInteger(n_iter));
    SET_VECTOR_ELT(res, 10, Rf_ScalarLogical(converged));
    SET_VECTOR_ELT(res, 11, Rf_ScalarReal(accept_rate));
    SET_VECTOR_ELT(res, 12, s_hbeta);
    SET_VECTOR_ELT(res, 13, s_hsig);
    SET_VECTOR_ELT(res, 14, s_hnu);
    SET_VECTOR_ELT(res, 15, s_halpha);

    Rf_unprotect(nprot);
    return res;
}
