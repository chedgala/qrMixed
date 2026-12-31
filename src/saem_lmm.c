/*
 * Algorithm 1: Pure C99 Exact Block Gibbs SAEM for Z-GH Linear Mixed-Effects
 * Quantile Regression with structured covariance projections (Proposition 4),
 * precomputed shift-coefficient spline for shape updates, Phase-2 recursive
 * Louis/Meilijson empirical information, and heavy-tailed Student-t_5 IS
 * observed log-likelihood.
 */

#include "qrmixed_internal.h"
#include <string.h>

static double logsumexp_arr(const double *a, int n) {
    double mx = a[0];
    for (int i = 1; i < n; ++i) if (a[i] > mx) mx = a[i];
    if (!R_FINITE(mx)) return mx;
    double s = 0.0;
    for (int i = 0; i < n; ++i) s += exp(a[i] - mx);
    return mx + log(s);
}

/* Shared helper for Student-t_df IS observed log-likelihood (LMM & NLMM) */
static double lmm_loglik_is(const double *y, const double *X, const double *Z,
                            const int *starts, const int *ni, int n, int N,
                            int k, int q, const double *beta, double sigma,
                            double p, int fam, double nu, double vt,
                            const double *Psi, const double *ranef,
                            const double *ranef_cov, int M_IS, double df_t) {
    double *L_psi = (double *)R_alloc((size_t)(q * q), sizeof(double));
    qr_chol(Psi, L_psi, q, 1e-10);
    double logdet_psi = qr_logdet_L(L_psi, q);
    double const_mvn = -0.5 * (double)q * log(2.0 * M_PI) - 0.5 * logdet_psi;

    double *Si = (double *)R_alloc((size_t)(q * q), sizeof(double));
    double *Li = (double *)R_alloc((size_t)(q * q), sizeof(double));
    double *zstd = (double *)R_alloc((size_t)q, sizeof(double));
    double *draw = (double *)R_alloc((size_t)q, sizeof(double));
    double *tmp = (double *)R_alloc((size_t)q, sizeof(double));
    double *lw = (double *)R_alloc((size_t)M_IS, sizeof(double));

    double total_ll = 0.0;
    for (int i = 0; i < n; ++i) {
        int s0 = starts[i], m_i = ni[i];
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
            /* log likelihood of y_i | b */
            double lp_y = 0.0;
            for (int j = 0; j < m_i; ++j) {
                int idx = s0 + j;
                double mu = 0.0;
                for (int r = 0; r < k; ++r) mu += X[idx + r * N] * beta[r];
                for (int r = 0; r < q; ++r) mu += Z[idx + r * N] * draw[r];
                lp_y += qr_logpdf_zgh(y[idx], mu, sigma, p, fam, nu, vt);
            }
            /* log prior N(0, Psi) */
            qr_solve_L(L_psi, draw, tmp, q);
            double q_prior = 0.0;
            for (int r = 0; r < q; ++r) q_prior += tmp[r] * tmp[r];
            double lp_prior = const_mvn - 0.5 * q_prior;
            /* log proposal t_df(mu_b, Si): quad = z2 / g */
            double lp_prop = const_t - 0.5 * (df_t + (double)q) * log1p(z2 / (g * df_t));
            lw[ell] = lp_y + lp_prior - lp_prop;
        }
        total_ll += logsumexp_arr(lw, M_IS) - log((double)M_IS);
        if ((i & 31) == 31) {
            PutRNGstate();
            R_CheckUserInterrupt();
            GetRNGstate();
        }
    }
    return total_ll;
}

SEXP C_qrmixed_saem_lmm(SEXP s_y, SEXP s_X, SEXP s_Z,
                        SEXP s_starts, SEXP s_ni,
                        SEXP s_p, SEXP s_fam, SEXP s_cov_struct,
                        SEXP s_nu_init, SEXP s_est_nu, SEXP s_nu_grid,
                        SEXP s_beta_init, SEXP s_sigma_init, SEXP s_Psi_init,
                        SEXP s_max_iter, SEXP s_m, SEXP s_c, SEXP s_n_chains,
                        SEXP s_tol_rel, SEXP s_M_IS) {
    const int N = LENGTH(s_y);
    const int n = LENGTH(s_ni);
    const int k = LENGTH(s_beta_init);
    const int q = Rf_nrows(s_Psi_init);
    const int max_iter = Rf_asInteger(s_max_iter);
    const int m = Rf_asInteger(s_m);
    const int n_chains = Rf_asInteger(s_n_chains);
    const int M_IS = Rf_asInteger(s_M_IS);
    const double p = Rf_asReal(s_p);
    const int fam = Rf_asInteger(s_fam);
    const int cov_struct = Rf_asInteger(s_cov_struct);
    const int est_nu = Rf_asLogical(s_est_nu);
    const double c_frac = Rf_asReal(s_c);
    const double tol_rel = Rf_asReal(s_tol_rel);
    const int G = LENGTH(s_nu_grid);

    const double *y = REAL(s_y);
    const double *X = REAL(s_X); /* column-major N x k */
    const double *Z = REAL(s_Z); /* column-major N x q */
    const int *starts = INTEGER(s_starts);
    const int *ni = INTEGER(s_ni);
    const double *nu_grid = REAL(s_nu_grid);

    int max_ni = 1;
    for (int i = 0; i < n; ++i) if (ni[i] > max_ni) max_ni = ni[i];

    const int n_alpha = qr_cov_n_params(q, cov_struct);
    const int npar = k + 1 + n_alpha + (est_nu ? 1 : 0);
    const int m_tot = m * n_chains;
    const double inv_m = 1.0 / (double)m_tot;
    const int m_nu = (m_tot < 2) ? m_tot : 2;
    const int K1 = (int)floor(c_frac * (double)max_iter + 0.5);

    /* Allocate outputs */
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

    /* Scratch allocations via R_alloc */
    double *beta      = (double *)R_alloc((size_t)k, sizeof(double));
    double *beta_new  = (double *)R_alloc((size_t)k, sizeof(double));
    double *Psi       = (double *)R_alloc((size_t)(q * q), sizeof(double));
    double *Psi_prev  = (double *)R_alloc((size_t)(q * q), sizeof(double));
    double *Psi_new   = (double *)R_alloc((size_t)(q * q), sizeof(double));
    double *Psi_inv   = (double *)R_alloc((size_t)(q * q), sizeof(double));

    double *s1 = (double *)R_alloc((size_t)N, sizeof(double));
    double *s2 = (double *)R_alloc((size_t)N, sizeof(double));
    double *s3 = (double *)R_alloc((size_t)(n * q), sizeof(double));
    double *s4 = (double *)R_alloc((size_t)(n * q * q), sizeof(double));
    double *s5 = (double *)R_alloc((size_t)n, sizeof(double));
    double *s1_mc = (double *)R_alloc((size_t)N, sizeof(double));
    double *s2_mc = (double *)R_alloc((size_t)N, sizeof(double));
    double *s3_mc = (double *)R_alloc((size_t)(n * q), sizeof(double));
    double *s4_mc = (double *)R_alloc((size_t)(n * q * q), sizeof(double));
    double *s5_mc = (double *)R_alloc((size_t)n, sizeof(double));

    double *score_acc = (double *)R_alloc((size_t)(n * npar), sizeof(double));
    double *score_mc  = (double *)R_alloc((size_t)(n * npar), sizeof(double));
    double *b_chains  = (double *)R_alloc((size_t)(n_chains * n * q), sizeof(double));
    double *u_buf     = (double *)R_alloc((size_t)max_ni, sizeof(double));
    double *inv_u     = (double *)R_alloc((size_t)max_ni, sizeof(double));
    double *om_buf    = (double *)R_alloc((size_t)max_ni, sizeof(double));
    double *Zb_buf    = (double *)R_alloc((size_t)max_ni, sizeof(double));
    double *Xb_buf    = (double *)R_alloc((size_t)N, sizeof(double));
    double *Xb_new    = (double *)R_alloc((size_t)N, sizeof(double));
    double *mu_nu_buf = (double *)R_alloc((size_t)(m_nu * N), sizeof(double));

    double *prec   = (double *)R_alloc((size_t)(q * q), sizeof(double));
    double *L_prec = (double *)R_alloc((size_t)(q * q), sizeof(double));
    double *rhs_b  = (double *)R_alloc((size_t)q, sizeof(double));
    double *tmp_q  = (double *)R_alloc((size_t)q, sizeof(double));
    double *tmp_q2 = (double *)R_alloc((size_t)q, sizeof(double));
    double *mu_b   = (double *)R_alloc((size_t)q, sizeof(double));
    double *d_b    = (double *)R_alloc((size_t)q, sizeof(double));
    double *eps_q  = (double *)R_alloc((size_t)q, sizeof(double));
    double *S4_bar = (double *)R_alloc((size_t)(q * q), sizeof(double));
    double *tr_D   = (double *)R_alloc((size_t)n_alpha, sizeof(double));
    double *qd_D   = (double *)R_alloc((size_t)n_alpha, sizeof(double));
    double *alpha_old = (double *)R_alloc((size_t)n_alpha, sizeof(double));
    double *alpha_new = (double *)R_alloc((size_t)n_alpha, sizeof(double));

    double *XtSX   = (double *)R_alloc((size_t)(k * k), sizeof(double));
    double *rhs_x  = (double *)R_alloc((size_t)k, sizeof(double));
    double *Lk     = (double *)R_alloc((size_t)(k * k), sizeof(double));
    double *tmp_k  = (double *)R_alloc((size_t)k, sizeof(double));

    double *Q_nu     = (double *)R_alloc((size_t)G, sizeof(double));
    double *vt_grid  = (double *)R_alloc((size_t)G, sizeof(double));
    double *log_grid = (double *)R_alloc((size_t)G, sizeof(double));
    double *vt_c2    = (double *)R_alloc((size_t)G, sizeof(double));
    double *sp_x     = (double *)R_alloc((size_t)G, sizeof(double));
    double *sp_c2    = (double *)R_alloc((size_t)G, sizeof(double));
    double *sp_work  = (double *)R_alloc((size_t)(4 * G + 4), sizeof(double));

    double *ranef_row = (double *)R_alloc((size_t)(n * q), sizeof(double));
    double *rcov_row  = (double *)R_alloc((size_t)(n * q * q), sizeof(double));
    int    *pair_fixed = (int *)R_alloc((size_t)q, sizeof(int));
    int    *paired_idx = (int *)R_alloc((size_t)q, sizeof(int));
    double *b_bar      = (double *)R_alloc((size_t)q, sizeof(double));
    double *delta_v    = (double *)R_alloc((size_t)q, sizeof(double));
    double *P_AA       = (double *)R_alloc((size_t)(q * q), sizeof(double));
    double *rhs_A      = (double *)R_alloc((size_t)q, sizeof(double));
    double *sol_A      = (double *)R_alloc((size_t)q, sizeof(double));
    double *L_sub      = (double *)R_alloc((size_t)(q * q), sizeof(double));
    double *tmp_sub    = (double *)R_alloc((size_t)q, sizeof(double));

    /* Detect random-effect columns that coincide identically with fixed-effect columns for PX-EM re-centering */
    for (int r = 0; r < q; ++r) {
        pair_fixed[r] = -1;
        for (int j = 0; j < k; ++j) {
            double max_diff = 0.0;
            for (int idx = 0; idx < N; ++idx) {
                double d = fabs(Z[idx + r * N] - X[idx + j * N]);
                if (d > max_diff) max_diff = d;
            }
            if (max_diff < 1e-12) {
                pair_fixed[r] = j;
                break;
            }
        }
    }

    /* Initialize parameters & zero accumulators */
    for (int r = 0; r < k; ++r) beta[r] = REAL(s_beta_init)[r];
    double sigma = Rf_asReal(s_sigma_init);
    double nu = Rf_asReal(s_nu_init);
    /* Convert input Psi (column-major) -> row-major */
    for (int a = 0; a < q; ++a) {
        for (int b = 0; b < q; ++b) {
            Psi[a * q + b] = REAL(s_Psi_init)[a + b * q];
        }
    }
    qr_project_cov(Psi, Psi_new, q, cov_struct, 1e-8);
    memcpy(Psi, Psi_new, (size_t)(q * q) * sizeof(double));

    memset(s1, 0, (size_t)N * sizeof(double));
    memset(s2, 0, (size_t)N * sizeof(double));
    memset(s3, 0, (size_t)(n * q) * sizeof(double));
    memset(s4, 0, (size_t)(n * q * q) * sizeof(double));
    memset(s5, 0, (size_t)n * sizeof(double));
    memset(score_acc, 0, (size_t)(n * npar) * sizeof(double));
    memset(b_chains, 0, (size_t)(n_chains * n * q) * sizeof(double));
    memset(Q_nu, 0, (size_t)G * sizeof(double));

    /* Precompute shift coefficient vartheta_p(nu_g) on shape grid ONCE */
    if (est_nu && G >= 2) {
        for (int g = 0; g < G; ++g) {
            log_grid[g] = log(nu_grid[g]);
            vt_grid[g] = qr_vartheta_p(fam, p, nu_grid[g]);
        }
        qr_spline_build(G, log_grid, vt_grid, vt_c2, sp_work);
    } else {
        vt_grid[0] = qr_vartheta_p(fam, p, nu);
    }

    int consec = 0, converged = 0, n_iter = max_iter;
    int nu_p2_cnt = 0;
    const int nu_save_start = m_tot - m_nu;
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
        qr_inv_spd(Psi, Psi_inv, q, L_prec, tmp_q, tmp_q2, 1e-10);
        if (compute_score) {
            qr_cov_deriv_trace_quad(Psi_inv, tmp_q, q, cov_struct, tr_D, NULL, tmp_q2);
        }

        /* Precompute X * beta */
        for (int idx = 0; idx < N; ++idx) {
            double xb = 0.0;
            for (int r = 0; r < k; ++r) xb += X[idx + r * N] * beta[r];
            Xb_buf[idx] = xb;
        }

        memset(s1_mc, 0, (size_t)N * sizeof(double));
        memset(s2_mc, 0, (size_t)N * sizeof(double));
        memset(s3_mc, 0, (size_t)(n * q) * sizeof(double));
        memset(s4_mc, 0, (size_t)(n * q * q) * sizeof(double));
        memset(s5_mc, 0, (size_t)n * sizeof(double));
        if (compute_score) memset(score_mc, 0, (size_t)(n * npar) * sizeof(double));

        /* Subject-major Gibbs loop: zero cache misses */
        for (int i = 0; i < n; ++i) {
            int s0 = starts[i], m_i = ni[i];
            int draw_idx = 0, nu_slot = 0;
            for (int ch = 0; ch < n_chains; ++ch) {
                double *b_st = b_chains + (ch * n + i) * q;
                for (int ell = 0; ell < m; ++ell) {
                    /* (i) Draw u_ij | y_ij, b_i */
                    for (int j = 0; j < m_i; ++j) {
                        int idx = s0 + j;
                        double zb = 0.0;
                        for (int r = 0; r < q; ++r) zb += Z[idx + r * N] * b_st[r];
                        double e = y[idx] - Xb_buf[idx] - zb;
                        double u = qr_rgig_one(lam_post, chi + e * e * inv_sig2, psi_post);
                        if (!R_FINITE(u) || u < 1e-18) u = 1e-18;
                        u_buf[j] = u;
                        inv_u[j] = 1.0 / u;
                    }
                    /* (ii) Exact block Gibbs draw b_i | y_i, u_i */
                    memcpy(prec, Psi_inv, (size_t)(q * q) * sizeof(double));
                    for (int r = 0; r < q; ++r) rhs_b[r] = 0.0;
                    for (int j = 0; j < m_i; ++j) {
                        int idx = s0 + j;
                        double w = inv_u[j] * inv_sig2;
                        double rv = y[idx] - Xb_buf[idx] - sig_vt * u_buf[j];
                        for (int r = 0; r < q; ++r) {
                            double zr = Z[idx + r * N];
                            rhs_b[r] += w * zr * rv;
                            for (int c = r; c < q; ++c) {
                                prec[r * q + c] += w * zr * Z[idx + c * N];
                            }
                        }
                    }
                    for (int r = 0; r < q; ++r) {
                        for (int c = 0; c < r; ++c) prec[r * q + c] = prec[c * q + r];
                        prec[r * q + r] += 1e-10;
                    }
                    qr_chol(prec, L_prec, q, 1e-10);
                    qr_solve_L(L_prec, rhs_b, tmp_q, q);
                    qr_solve_Lt(L_prec, tmp_q, mu_b, q);
                    for (int r = 0; r < q; ++r) eps_q[r] = norm_rand();
                    qr_solve_Lt(L_prec, eps_q, d_b, q);
                    for (int r = 0; r < q; ++r) b_st[r] = mu_b[r] + d_b[r];

                    /* (iii) Rao-Blackwellized weights omega_ij */
                    double s5_add = 0.0, ee_w = 0.0, e_sum = 0.0;
                    for (int j = 0; j < m_i; ++j) {
                        int idx = s0 + j;
                        double zb = 0.0;
                        for (int r = 0; r < q; ++r) zb += Z[idx + r * N] * b_st[r];
                        Zb_buf[j] = zb;
                        double e_new = y[idx] - Xb_buf[idx] - zb;
                        double om = qr_gig_inv_eval(&gig_ctx, chi + e_new * e_new * inv_sig2);
                        if (!R_FINITE(om) || om > 1e12) om = 1e12;
                        om_buf[j] = om;
                        s1_mc[idx] += om;
                        s2_mc[idx] += om * zb;
                        double ymzb = y[idx] - zb;
                        s5_add += om * ymzb * ymzb;
                        if (compute_score) {
                            double we_m = inv_sig2 * om * e_new - inv_sig * vt;
                            for (int r = 0; r < k; ++r) {
                                score_mc[i * npar + r] += X[idx + r * N] * we_m;
                            }
                            ee_w += om * e_new * e_new;
                            e_sum += e_new;
                        }
                        if (do_nu && draw_idx >= nu_save_start) {
                            mu_nu_buf[nu_slot * N + idx] = Xb_buf[idx] + zb;
                        }
                    }
                    s5_mc[i] += s5_add;
                    for (int r = 0; r < q; ++r) {
                        s3_mc[i * q + r] += b_st[r];
                        for (int c = 0; c < q; ++c) {
                            s4_mc[(i * q + r) * q + c] += b_st[r] * b_st[c];
                        }
                    }
                    if (compute_score) {
                        score_mc[i * npar + k] += -(double)m_i * inv_sig +
                            inv_sig2 * inv_sig * ee_w - inv_sig2 * vt * e_sum;
                        qr_cov_deriv_trace_quad(Psi_inv, b_st, q, cov_struct,
                                                NULL, qd_D, tmp_q2);
                        for (int r = 0; r < n_alpha; ++r) {
                            score_mc[i * npar + k + 1 + r] += -0.5 * tr_D[r] + 0.5 * qd_D[r];
                        }
                    }
                    if (do_nu && draw_idx >= nu_save_start) ++nu_slot;
                    ++draw_idx;
                }
            }
        }

        /* SA update */
        for (int idx = 0; idx < N; ++idx) {
            s1[idx] += delta * (s1_mc[idx] * inv_m - s1[idx]);
            s2[idx] += delta * (s2_mc[idx] * inv_m - s2[idx]);
        }
        for (int a = 0; a < n * q; ++a) s3[a] += delta * (s3_mc[a] * inv_m - s3[a]);
        for (int a = 0; a < n * q * q; ++a) s4[a] += delta * (s4_mc[a] * inv_m - s4[a]);
        for (int i = 0; i < n; ++i) s5[i] += delta * (s5_mc[i] * inv_m - s5[i]);

        /* M-step (i): closed-form WLS for beta */
        memset(XtSX, 0, (size_t)(k * k) * sizeof(double));
        memset(rhs_x, 0, (size_t)k * sizeof(double));
        for (int idx = 0; idx < N; ++idx) {
            double w = s1[idx];
            double ry = w * y[idx] - s2[idx] - sig_vt;
            for (int r = 0; r < k; ++r) {
                double xr = X[idx + r * N];
                rhs_x[r] += xr * ry;
                for (int c = r; c < k; ++c) XtSX[r * k + c] += w * xr * X[idx + c * N];
            }
        }
        for (int r = 0; r < k; ++r) {
            for (int c = 0; c < r; ++c) XtSX[r * k + c] = XtSX[c * k + r];
            XtSX[r * k + r] += 1e-10;
        }
        qr_solve_spd(XtSX, rhs_x, beta_new, k, Lk, tmp_k, 1e-10);

        /* M-step (ii): unique positive root for sigma */
        for (int idx = 0; idx < N; ++idx) {
            double xb = 0.0;
            for (int r = 0; r < k; ++r) xb += X[idx + r * N] * beta_new[r];
            Xb_new[idx] = xb;
        }
        double S1 = 0.0, S2 = 0.0;
        for (int i = 0; i < n; ++i) {
            int s0 = starts[i], m_i = ni[i];
            for (int j = 0; j < m_i; ++j) {
                int idx = s0 + j;
                double zb_m = 0.0;
                for (int r = 0; r < q; ++r) zb_m += Z[idx + r * N] * s3[i * q + r];
                S1 += y[idx] - Xb_new[idx] - zb_m;
            }
            S2 += s5[i];
        }
        for (int r = 0; r < k; ++r) {
            double tmp_s = 0.0;
            for (int idx = 0; idx < N; ++idx) tmp_s += X[idx + r * N] * (s1[idx] * y[idx] - s2[idx]);
            S2 -= 2.0 * beta_new[r] * tmp_s;
            double bAb = 0.0;
            for (int c = 0; c < k; ++c) bAb += XtSX[r * k + c] * beta_new[c];
            S2 += beta_new[r] * bAb;
        }
        if (S2 < 1e-12) S2 = 1e-12;
        double disc = (vt * S1) * (vt * S1) + 4.0 * (double)N * S2;
        double sigma_new = (-vt * S1 + sqrt(fmax(disc, 0.0))) / (2.0 * (double)N);
        if (sigma_new < 1e-6) sigma_new = 1e-6;

        /* M-step (iii): structured covariance projection (Proposition 4) + Phase-1 PX-EM re-centering */
        memset(S4_bar, 0, (size_t)(q * q) * sizeof(double));
        for (int i = 0; i < n; ++i) {
            for (int a = 0; a < q * q; ++a) S4_bar[a] += s4[i * q * q + a];
        }
        for (int a = 0; a < q * q; ++a) S4_bar[a] /= (double)n;
        if (it < K1) {
            int qA = 0;
            for (int r = 0; r < q; ++r) {
                double sm = 0.0;
                for (int i = 0; i < n; ++i) sm += s3[i * q + r];
                b_bar[r] = sm / (double)n;
                delta_v[r] = 0.0;
                if (pair_fixed[r] >= 0) paired_idx[qA++] = r;
            }
            if (qA > 0) {
                /* Exact conditional PX-EM shift: P_AA * delta_A = (Psi_inv * b_bar)_A */
                for (int a = 0; a < qA; ++a) {
                    int ra = paired_idx[a];
                    double g = 0.0;
                    for (int c = 0; c < q; ++c) g += Psi_inv[ra * q + c] * b_bar[c];
                    rhs_A[a] = g;
                    for (int b = 0; b < qA; ++b) {
                        P_AA[a * qA + b] = Psi_inv[ra * q + paired_idx[b]];
                    }
                }
                qr_solve_spd(P_AA, rhs_A, sol_A, qA, L_sub, tmp_sub, 1e-10);
                int do_shift = 0;
                for (int a = 0; a < qA; ++a) {
                    if (R_FINITE(sol_A[a]) && fabs(sol_A[a]) > 1e-12) {
                        delta_v[paired_idx[a]] = sol_A[a];
                        do_shift = 1;
                    }
                }
                if (do_shift) {
                    for (int r = 0; r < q; ++r) {
                        if (pair_fixed[r] >= 0 && fabs(delta_v[r]) > 1e-12) {
                            beta_new[pair_fixed[r]] += delta_v[r];
                            for (int ch = 0; ch < n_chains; ++ch) {
                                for (int i = 0; i < n; ++i) {
                                    b_chains[(ch * n + i) * q + r] -= delta_v[r];
                                }
                            }
                        }
                    }
                    for (int a = 0; a < q; ++a) {
                        for (int b = 0; b < q; ++b) {
                            S4_bar[a * q + b] += -delta_v[a] * b_bar[b]
                                                 - b_bar[a] * delta_v[b]
                                                 + delta_v[a] * delta_v[b];
                        }
                    }
                    /* Keep mu_nu_buf invariant: Xb_new remains unshifted for Q_nu adjustment */
                }
            }
        }
        qr_project_cov(S4_bar, Psi_new, q, cov_struct, 1e-8);
        /* Simulated annealing variance floor during first half of Phase 1 */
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

        /* M-step (iv): spline-grid shape parameter update */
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
                double qg = 0.0;
                double vtg = vt_grid[g];
                double nug = nu_grid[g];
                for (int s = 0; s < m_nu; ++s) {
                    const double *mu_s = mu_nu_buf + s * N;
                    for (int idx = 0; idx < N; ++idx) {
                        double mu_adj = mu_s[idx] + (Xb_new[idx] - Xb_buf[idx]);
                        qg += qr_logpdf_zgh(y[idx], mu_adj, sigma_new, p, fam, nug, vtg);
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
                        const double *mu_s = mu_nu_buf + s * N;
                        for (int j = 0; j < m_i; ++j) {
                            int idx = s0 + j;
                            double mu_adj = mu_s[idx] + (Xb_new[idx] - Xb_buf[idx]);
                            ds += (qr_logpdf_zgh(y[idx], mu_adj, sigma_new, p, fam, nu_p, vt_p) -
                                   qr_logpdf_zgh(y[idx], mu_adj, sigma_new, p, fam, nu_m, vt_m)) / denom;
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

        /* Convergence check (Phase 2 only) */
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

    /* Random effects conditional covariance for Student-t_5 IS proposal */
    for (int i = 0; i < n; ++i) {
        for (int r = 0; r < q; ++r) ranef_row[i * q + r] = s3[i * q + r];
        for (int r = 0; r < q; ++r) {
            for (int c = 0; c < q; ++c) {
                rcov_row[(i * q + r) * q + c] =
                    s4[(i * q + r) * q + c] - s3[i * q + r] * s3[i * q + c];
            }
        }
        qr_project_cov(rcov_row + i * q * q, rcov_row + i * q * q, q, COV_SYMM, 1e-6);
    }

    double vt_fin = qr_vartheta_p(fam, p, nu);
    double ll = lmm_loglik_is(y, X, Z, starts, ni, n, N, k, q, beta, sigma, p,
                              fam, nu, vt_fin, Psi, ranef_row, rcov_row, M_IS, 5.0);
    PutRNGstate();

    /* Copy outputs to R column-major layouts */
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
    memcpy(REAL(s_weights), s1, (size_t)N * sizeof(double));

    const char *names[] = {
        "beta", "sigma", "Psi", "nu", "loglik", "score_i",
        "ranef", "ranef_cov", "weights", "n_iter", "converged",
        "hist_beta", "hist_sigma", "hist_nu", "hist_alpha", ""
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
    SET_VECTOR_ELT(res, 11, s_hbeta);
    SET_VECTOR_ELT(res, 12, s_hsig);
    SET_VECTOR_ELT(res, 13, s_hnu);
    SET_VECTOR_ELT(res, 14, s_halpha);

    Rf_unprotect(nprot);
    return res;
}
