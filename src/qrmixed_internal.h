#ifndef QRMIXED_INTERNAL_H
#define QRMIXED_INTERNAL_H

#define R_NO_REMAP
#define STRICT_R_HEADERS

#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <math.h>
#include <stddef.h>

/* Canonical Z-GH subfamilies */
enum {
    FAM_ALD       = 0,
    FAM_ZVG       = 1,
    FAM_ZGHST     = 2,
    FAM_ZNIG      = 3,
    FAM_ZHD       = 4,
    FAM_ZGHHALF   = 5
};

/* Random-effects covariance structures (Proposition 4) */
enum {
    COV_SYMM      = 0,
    COV_DIAG      = 1,
    COV_IDENT     = 2,
    COV_COMPSYMM  = 3
};

/* --- gig_c99.c --- */
double qr_rgig_one(double lam, double chi, double psi);
SEXP C_qrmixed_rgig(SEXP s_n, SEXP s_lam, SEXP s_chi, SEXP s_psi);

/* --- zgh_math.c --- */
void   qr_gig_prior(int fam, double nu, double *lam, double *chi, double *psi);
double qr_log_kv(double v, double x);
double qr_gig_moment(double lam, double chi, double psi, int k);
double qr_dual_pdf(double r, int fam, double nu);
double qr_dual_cdf(double r, int fam, double nu);
double qr_vartheta_p(int fam, double p, double nu);
double qr_logpdf_zgh(double y, double mu, double sigma, double p,
                     int fam, double nu, double vt);
double qr_cdf_zgh_scalar(double z, double p, int fam, double nu, double vt);
double qr_implicit_weight(double z, int fam, double nu, double vt);

/* Fast cubic spline table for log(K_{|lam-1|}(x) / K_{|lam|}(x)) and vartheta_p(log nu) */
#define QR_RATIO_KNOTS 96
typedef struct {
    int    use_spline;
    double lam;
    double psi;
    double v0, v1, d;
    double log_xmin, log_xmax, h;
    double y[QR_RATIO_KNOTS];
    double c2[QR_RATIO_KNOTS];
} qr_gig_inv_cache_t;

void   qr_gig_inv_cache_init(qr_gig_inv_cache_t *ctx, double lam, double psi);
double qr_gig_inv_eval(const qr_gig_inv_cache_t *ctx, double chi);

typedef struct {
    int    n;
    double *x;
    double *y;
    double *c2;
} qr_spline_t;

void   qr_spline_build(int n, const double *x, const double *y, double *c2,
                       double *work);
double qr_spline_eval(int n, const double *x, const double *y, const double *c2,
                      double xv);
double qr_maximize_spline_grid(const double *grid, const double *qvals, int G,
                               double *xbuf, double *c2buf, double *work);

SEXP C_qrmixed_vartheta_p(SEXP s_fam, SEXP s_p, SEXP s_nu);
SEXP C_qrmixed_dzgh(SEXP s_y, SEXP s_mu, SEXP s_sigma, SEXP s_p,
                    SEXP s_fam, SEXP s_nu, SEXP s_log);
SEXP C_qrmixed_pzgh(SEXP s_q, SEXP s_mu, SEXP s_sigma, SEXP s_p,
                    SEXP s_fam, SEXP s_nu, SEXP s_lower, SEXP s_logp);
SEXP C_qrmixed_rzgh(SEXP s_n, SEXP s_mu, SEXP s_sigma, SEXP s_p,
                    SEXP s_fam, SEXP s_nu);
SEXP C_qrmixed_weights(SEXP s_z, SEXP s_p, SEXP s_fam, SEXP s_nu);
SEXP C_qrmixed_gig_moment(SEXP s_lam, SEXP s_chi, SEXP s_psi, SEXP s_k);

/* --- linalg_c99.c --- */
int    qr_chol(const double *A, double *L, int q, double floor_val);
void   qr_solve_L(const double *L, const double *b, double *x, int q);
void   qr_solve_Lt(const double *L, const double *b, double *x, int q);
int    qr_solve_spd(const double *A, const double *b, double *x, int q,
                    double *Lbuf, double *tmpbuf, double floor_val);
int    qr_inv_spd(const double *A, double *Ainv, int q,
                  double *Lbuf, double *ebuf, double *tbuf, double floor_val);
double qr_logdet_L(const double *L, int q);
void   qr_px_gram(const double *W, int n, int ldw, int nA, double *WtW);
int    qr_px_shift(const double *Psi_inv, const double *s3, const double *W,
                   const double *WtW, const int *rA, int n, int q, int ldw, int nA,
                   double *gam, double *delta, double *work);
void   qr_shift_moments(double *m1, double *m2, const double *delta, int q);
void   qr_project_cov(const double *S4, double *Psi, int q, int cov_struct,
                      double floor_val);
int    qr_cov_n_params(int q, int cov_struct);
void   qr_pack_cov_alpha(const double *Psi, int q, int cov_struct, double *alpha);
void   qr_cov_deriv_trace_quad(const double *Psi_inv, const double *b,
                               int q, int cov_struct, double *tr_out,
                               double *quad_out, double *work);

/* --- rpn_vm.c --- */
typedef struct {
    int n_ops;
    const int *ops;
    const int *args;
    const double *consts;
    int n_consts;
} qr_bc_t;

typedef struct {
    int n_out;
    const int *ops;
    const int *args;
    const double *consts;
    const int *op_starts;
    const int *const_starts;
} qr_jac_bc_t;

double qr_eval_bc_one(const int *ops, const int *args, int n_ops,
                      const double *consts, double x,
                      const double *fixed, int k,
                      const double *random, int q,
                      const double *covar, int nc, int j, int ni);
void   qr_eval_bc_subj(const qr_bc_t *bc, const double *xi, int ni,
                       const double *cov_i, int nc,
                       const double *fixed, int k,
                       const double *random, int q,
                       double *out);
void   qr_eval_jac_subj(const qr_jac_bc_t *jbc, const double *xi, int ni,
                        const double *cov_i, int nc,
                        const double *fixed, int k,
                        const double *random, int q,
                        double *out);
SEXP   C_qrmixed_eval_bc(SEXP s_x, SEXP s_fixed, SEXP s_random, SEXP s_covar,
                         SEXP s_nc, SEXP s_ops, SEXP s_args, SEXP s_consts);

/* --- saem_lmm.c --- */
SEXP C_qrmixed_saem_lmm(SEXP s_y, SEXP s_X, SEXP s_Z,
                        SEXP s_starts, SEXP s_ni,
                        SEXP s_p, SEXP s_fam, SEXP s_cov_struct,
                        SEXP s_nu_init, SEXP s_est_nu, SEXP s_nu_grid,
                        SEXP s_beta_init, SEXP s_sigma_init, SEXP s_Psi_init,
                        SEXP s_max_iter, SEXP s_m, SEXP s_c, SEXP s_n_chains,
                        SEXP s_tol_rel, SEXP s_M_IS);

/* --- saem_nlmm.c --- */
SEXP C_qrmixed_saem_nlmm(SEXP s_y, SEXP s_x, SEXP s_covar, SEXP s_nc,
                         SEXP s_starts, SEXP s_ni,
                         SEXP s_bc, SEXP s_jbeta, SEXP s_jb,
                         SEXP s_k, SEXP s_q,
                         SEXP s_p, SEXP s_fam, SEXP s_cov_struct,
                         SEXP s_nu_init, SEXP s_est_nu, SEXP s_nu_grid,
                         SEXP s_beta_init, SEXP s_sigma_init, SEXP s_Psi_init,
                         SEXP s_max_iter, SEXP s_m, SEXP s_c, SEXP s_gn_steps,
                         SEXP s_lm_damping, SEXP s_tol_rel, SEXP s_M_IS);

#endif /* QRMIXED_INTERNAL_H */
