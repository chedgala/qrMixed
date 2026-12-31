/*
 * Pure C99 mathematics for Zero-Quantile Generalized Hyperbolic (Z-GH)
 * distributions: dual densities, adaptive 15-point Gauss-Kronrod quadrature,
 * safeguarded Newton-Raphson solver for the deterministic shift coefficient
 * vartheta_p(nu), natural cubic splines, and exact Bessel shortcuts.
 */

#include "qrmixed_internal.h"

/* ------------------------------------------------------------------------- */
/* Prior GIG(lam, chi, psi) mapping for the six canonical Z-GH members       */
/* ------------------------------------------------------------------------- */
void qr_gig_prior(int fam, double nu, double *lam, double *chi, double *psi) {
    switch (fam) {
    case FAM_ALD:
        *lam = 1.0; *chi = 0.0; *psi = 2.0; break;
    case FAM_ZVG:
        *lam = nu; *chi = 0.0; *psi = 2.0 * nu; break;
    case FAM_ZGHST:
        *lam = -0.5 * nu; *chi = nu; *psi = 0.0; break;
    case FAM_ZNIG:
        *lam = -0.5; *chi = nu; *psi = nu; break;
    case FAM_ZHD:
        *lam = -1.0; *chi = nu; *psi = nu; break;
    case FAM_ZGHHALF:
        *lam = 0.5; *chi = nu; *psi = nu; break;
    default:
        *lam = 1.0; *chi = 0.0; *psi = 2.0; break;
    }
}

/* ------------------------------------------------------------------------- */
/* Numerically stable log K_v(x) using closed forms + Rf_bessel_k(..., 2.0)  */
/* ------------------------------------------------------------------------- */
double qr_log_kv(double v, double x) {
    double abs_v = fabs(v);
    double xs = (x > 1e-300) ? x : 1e-300;
    if (fabs(abs_v - 0.5) < 1e-13) {
        return 0.5 * log(0.5 * M_PI) - 0.5 * log(xs) - xs;
    }
    if (fabs(abs_v - 1.5) < 1e-13) {
        return 0.5 * log(0.5 * M_PI) - 0.5 * log(xs) - xs + log1p(1.0 / xs);
    }
    if (fabs(abs_v - 2.5) < 1e-13) {
        return 0.5 * log(0.5 * M_PI) - 0.5 * log(xs) - xs +
               log1p(3.0 / xs + 3.0 / (xs * xs));
    }
    double kve = Rf_bessel_k(xs, abs_v, 2.0);
    if (R_FINITE(kve) && kve > 0.0) {
        return log(kve) - xs;
    }
    /* Small-x asymptotic fallback */
    if (abs_v > 0.0) {
        return log(0.5) + Rf_lgammafn(abs_v) - abs_v * (log(xs) - log(2.0));
    }
    double v0 = -log(xs * 0.5) - 0.57721566490153286061;
    return log((v0 > 1e-300) ? v0 : 1e-300);
}

/* ------------------------------------------------------------------------- */
/* Exact GIG(lam, chi, psi) moments E[U^k]                                   */
/* ------------------------------------------------------------------------- */
double qr_gig_moment(double lam, double chi, double psi, int k) {
    int zc = (chi <= 1e-24);
    int zp = (psi <= 1e-24);
    if (zc && zp) return R_NaN;
    if (zc) {
        if (lam + (double)k <= 0.0) return R_PosInf;
        double rate = 0.5 * psi;
        return exp(Rf_lgammafn(lam + (double)k) - Rf_lgammafn(lam) -
                   (double)k * log(rate));
    }
    if (zp) {
        double alpha = -lam;
        if (alpha - (double)k <= 0.0) return R_PosInf;
        double scale = 0.5 * chi;
        return exp(Rf_lgammafn(alpha - (double)k) - Rf_lgammafn(alpha) +
                   (double)k * log(scale));
    }
    /* Fast exact closed forms */
    if (fabs(lam - 0.5) < 1e-13 && k == -1) return sqrt(psi / chi);
    if (fabs(lam - 0.5) < 1e-13 && k ==  1) return sqrt(chi / psi) + 1.0 / psi;
    if (fabs(lam + 0.5) < 1e-13 && k ==  1) return sqrt(chi / psi);
    if (fabs(lam + 0.5) < 1e-13 && k == -1) return sqrt(psi / chi) + 1.0 / chi;
    if (k == -1 && fabs(lam + 1.0) < 1e-13) {
        double x = sqrt(chi * psi);
        double k0 = Rf_bessel_k(x, 0.0, 2.0);
        double k1 = Rf_bessel_k(x, 1.0, 2.0);
        if (R_FINITE(k0) && R_FINITE(k1) && k1 > 0.0) {
            return sqrt(psi / chi) * (k0 / k1 + 2.0 / x);
        }
    }
    if (k == -1 && fabs(lam) < 1e-13) {
        double x = sqrt(chi * psi);
        double k0 = Rf_bessel_k(x, 0.0, 2.0);
        double k1 = Rf_bessel_k(x, 1.0, 2.0);
        if (R_FINITE(k0) && R_FINITE(k1) && k0 > 0.0) {
            return sqrt(psi / chi) * (k1 / k0);
        }
    }
    if (k == -1 && fabs(lam + 1.5) < 1e-13) {
        double x = sqrt(chi * psi);
        return sqrt(psi / chi) * (x * x + 3.0 * x + 3.0) / (x * x + x);
    }
    if (k == -1 && fabs(lam - 1.5) < 1e-13) {
        double x = sqrt(chi * psi);
        return sqrt(psi / chi) * x / (x + 1.0);
    }
    double x = sqrt(chi * psi);
    double lv = 0.5 * (double)k * (log(chi) - log(psi)) +
                qr_log_kv(lam + (double)k, x) - qr_log_kv(lam, x);
    if (lv > 700.0) return exp(700.0);
    if (lv < -700.0) return 0.0;
    return exp(lv);
}

/* ------------------------------------------------------------------------- */
/* Natural cubic spline (Thomas tridiagonal solver)                          */
/* ------------------------------------------------------------------------- */
void qr_spline_build(int n, const double *x, const double *y, double *c2,
                     double *work) {
    /* work must have size >= 3 * n */
    double *h = work;
    double *dl = work + n;
    double *rhs = work + 2 * n;
    c2[0] = 0.0;
    c2[n - 1] = 0.0;
    if (n <= 2) return;
    for (int i = 0; i < n - 1; ++i) h[i] = x[i + 1] - x[i];
    /* Forward sweep for natural spline (c2[0] = c2[n-1] = 0) */
    for (int i = 1; i < n - 1; ++i) {
        dl[i] = 2.0 * (h[i - 1] + h[i]);
        rhs[i] = 6.0 * ((y[i + 1] - y[i]) / h[i] - (y[i] - y[i - 1]) / h[i - 1]);
    }
    for (int i = 2; i < n - 1; ++i) {
        double w = h[i - 1] / dl[i - 1];
        dl[i] -= w * h[i - 1];
        rhs[i] -= w * rhs[i - 1];
    }
    c2[n - 2] = rhs[n - 2] / dl[n - 2];
    for (int i = n - 3; i >= 1; --i) {
        c2[i] = (rhs[i] - h[i] * c2[i + 1]) / dl[i];
    }
}

double qr_spline_eval(int n, const double *x, const double *y, const double *c2,
                      double xv) {
    if (n == 1) return y[0];
    int lo = 0, hi = n - 1;
    if (xv <= x[0]) { lo = 0; hi = 1; }
    else if (xv >= x[n - 1]) { lo = n - 2; hi = n - 1; }
    else {
        while (hi - lo > 1) {
            int mid = (lo + hi) >> 1;
            if (x[mid] <= xv) lo = mid; else hi = mid;
        }
    }
    double h = x[hi] - x[lo];
    double a = (x[hi] - xv) / h;
    double b = (xv - x[lo]) / h;
    return a * y[lo] + b * y[hi] +
           ((a * a * a - a) * c2[lo] + (b * b * b - b) * c2[hi]) * (h * h) / 6.0;
}

double qr_maximize_spline_grid(const double *grid, const double *qvals, int G,
                               double *xbuf, double *c2buf, double *work) {
    if (G <= 1) return grid[0];
    int good = 0;
    for (int i = 0; i < G; ++i) {
        if (R_FINITE(qvals[i])) {
            xbuf[good] = log(grid[i]);
            work[3 * G + good] = qvals[i]; /* temporary copy of good y */
            ++good;
        }
    }
    if (good < 4) {
        int best = 0;
        double bv = -R_PosInf;
        for (int i = 0; i < G; ++i) {
            if (R_FINITE(qvals[i]) && qvals[i] > bv) { bv = qvals[i]; best = i; }
        }
        return grid[best];
    }
    double *ygood = work + 3 * G;
    qr_spline_build(good, xbuf, ygood, c2buf, work);
    double x0 = xbuf[0], x1 = xbuf[good - 1];
    double best_x = x0, best_y = -R_PosInf;
    int nf = 400;
    for (int i = 0; i <= nf; ++i) {
        double xv = x0 + (x1 - x0) * (double)i / (double)nf;
        double yv = qr_spline_eval(good, xbuf, ygood, c2buf, xv);
        if (yv > best_y) { best_y = yv; best_x = xv; }
    }
    return exp(best_x);
}

/* ------------------------------------------------------------------------- */
/* Per-iteration cubic spline cache for E[U^-1 | y, b]                       */
/* ------------------------------------------------------------------------- */
void qr_gig_inv_cache_init(qr_gig_inv_cache_t *ctx, double lam, double psi) {
    ctx->lam = lam;
    ctx->psi = psi;
    ctx->v0 = fabs(lam);
    ctx->v1 = fabs(lam - 1.0);
    ctx->d = ctx->v1 * ctx->v1 - ctx->v0 * ctx->v0;
    if (psi <= 1e-24 || fabs(ctx->v0 - 0.0) < 1e-12 ||
        fabs(ctx->v0 - 0.5) < 1e-12 || fabs(ctx->v0 - 1.0) < 1e-12 ||
        fabs(ctx->v0 - 1.5) < 1e-12) {
        ctx->use_spline = 0;
        return;
    }
    ctx->use_spline = 1;
    ctx->log_xmin = log(1e-4);
    ctx->log_xmax = log(180.0);
    ctx->h = (ctx->log_xmax - ctx->log_xmin) / (double)(QR_RATIO_KNOTS - 1);
    double xk[QR_RATIO_KNOTS];
    double work[3 * QR_RATIO_KNOTS];
    for (int i = 0; i < QR_RATIO_KNOTS; ++i) {
        xk[i] = ctx->log_xmin + (double)i * ctx->h;
        double xv = exp(xk[i]);
        ctx->y[i] = qr_log_kv(ctx->v1, xv) - qr_log_kv(ctx->v0, xv);
    }
    qr_spline_build(QR_RATIO_KNOTS, xk, ctx->y, ctx->c2, work);
}

double qr_gig_inv_eval(const qr_gig_inv_cache_t *ctx, double chi) {
    if (!ctx->use_spline || chi <= 1e-24) {
        return qr_gig_moment(ctx->lam, chi, ctx->psi, -1);
    }
    double x = sqrt(chi * ctx->psi);
    if (x < 1e-4) {
        return qr_gig_moment(ctx->lam, chi, ctx->psi, -1);
    }
    if (x > 180.0) {
        double d = ctx->d;
        double ratio = 1.0 + d / (2.0 * x) + d * (d - 2.0) / (8.0 * x * x);
        return sqrt(ctx->psi / chi) * ratio;
    }
    double lx = log(x);
    int idx = (int)((lx - ctx->log_xmin) / ctx->h);
    if (idx < 0) idx = 0;
    if (idx >= QR_RATIO_KNOTS - 1) idx = QR_RATIO_KNOTS - 2;
    double xlo = ctx->log_xmin + (double)idx * ctx->h;
    double h = ctx->h;
    double a = (xlo + h - lx) / h;
    double b = (lx - xlo) / h;
    double lr = a * ctx->y[idx] + b * ctx->y[idx + 1] +
                ((a * a * a - a) * ctx->c2[idx] +
                 (b * b * b - b) * ctx->c2[idx + 1]) * (h * h) / 6.0;
    if (lr > 700.0) lr = 700.0;
    if (lr < -700.0) lr = -700.0;
    return sqrt(ctx->psi / chi) * exp(lr);
}

/* ------------------------------------------------------------------------- */
/* Adaptive 15-point Gauss-Kronrod quadrature (for dual_cdf & cdf_zgh)       */
/* ------------------------------------------------------------------------- */
static const double GK_X[8] = {
    0.991455371120812639206854697526329,
    0.949107912342758524526189684047851,
    0.864864423359769072789712788640926,
    0.741531185599394439863864773280788,
    0.586087235437691130367097530350368,
    0.405845151377397166906606412076961,
    0.207784955007898467600689403773245,
    0.0
};
static const double GK_WK[8] = {
    0.022935322010529224963732008058970,
    0.063092092629978553290700663189204,
    0.104790010322250183839876322541518,
    0.140653259715525918745189590510238,
    0.169004726639267902826583426598550,
    0.190350578064785409913256402421014,
    0.204432940075298892414161999234649,
    0.209482141084727828012999174891714
};
static const double GK_WG[4] = {
    0.129484966168869693270611432679082,
    0.279705391489276667901467771423780,
    0.381830050505118944950369775488975,
    0.417959183673469387755102040816327
};

typedef double (*qr_integrand_t)(double t, const void *par);

static double gk15_step(qr_integrand_t fn, const void *par, double a, double b,
                        double *err_out) {
    double mid = 0.5 * (a + b);
    double hl = 0.5 * (b - a);
    double f0 = fn(mid, par);
    double ik = GK_WK[7] * f0;
    double ig = GK_WG[3] * f0;
    for (int i = 0; i < 7; ++i) {
        double dx = hl * GK_X[i];
        double fs = fn(mid - dx, par) + fn(mid + dx, par);
        ik += GK_WK[i] * fs;
        if (i == 1) ig += GK_WG[0] * fs;
        else if (i == 3) ig += GK_WG[1] * fs;
        else if (i == 5) ig += GK_WG[2] * fs;
    }
    double rk = ik * hl;
    double rg = ig * hl;
    *err_out = fabs(rk - rg);
    return rk;
}

static double gk15_adapt(qr_integrand_t fn, const void *par, double a, double b,
                         double epsabs, double epsrel, int depth) {
    double err = 0.0;
    double val = gk15_step(fn, par, a, b, &err);
    double tol = fmax(epsabs, epsrel * fabs(val));
    if (err <= tol || depth <= 0 || fabs(b - a) < 1e-13) {
        return val;
    }
    double mid = 0.5 * (a + b);
    return gk15_adapt(fn, par, a, mid, 0.5 * epsabs, epsrel, depth - 1) +
           gk15_adapt(fn, par, mid, b, 0.5 * epsabs, epsrel, depth - 1);
}

/* ------------------------------------------------------------------------- */
/* Dual density f_R(r), dual CDF F_R(r), and vartheta_p(nu) solver           */
/* ------------------------------------------------------------------------- */
double qr_dual_pdf(double r, int fam, double nu) {
    if (fam == FAM_ALD)   return Rf_dt(r, 2.0, 0);
    if (fam == FAM_ZVG)   return Rf_dt(r, 2.0 * nu, 0);
    if (fam == FAM_ZGHST) {
        double a = 0.5 * nu;
        double ar = fabs(r);
        double sq = sqrt(nu);
        double log_c = a * log(a) + log(2.0) - 0.5 * log(2.0 * M_PI) -
                       Rf_lgammafn(a);
        if (ar < 1e-12) {
            if (a > 0.5) {
                double ll = log_c + log(0.5) + Rf_lgammafn(a - 0.5) +
                            (a - 0.5) * log(2.0) - (2.0 * a - 1.0) * log(sq);
                return exp(ll);
            }
            return R_PosInf;
        }
        double lp = log_c + (a - 0.5) * log(ar / sq) + qr_log_kv(a - 0.5, sq * ar);
        return (lp < -700.0) ? 0.0 : exp(fmin(lp, 700.0));
    }
    if (fam == FAM_ZHD) {
        double log_c = -log(2.0) - 0.5 * log(nu) - qr_log_kv(1.0, nu);
        double lp = log_c - sqrt(nu * (nu + r * r));
        return (lp < -700.0) ? 0.0 : exp(fmin(lp, 700.0));
    }
    double lam, chi, psi;
    qr_gig_prior(fam, nu, &lam, &chi, &psi);
    double s = sqrt(chi * psi);
    double log_c = 0.5 * lam * (log(psi) - log(chi)) - 0.5 * log(2.0 * M_PI) -
                   qr_log_kv(lam, s);
    double pr = psi + r * r;
    double lp = log_c - 0.5 * (lam + 0.5) * (log(pr) - log(chi)) +
                qr_log_kv(lam + 0.5, sqrt(chi * pr));
    return (lp < -700.0) ? 0.0 : exp(fmin(lp, 700.0));
}

typedef struct { int fam; double nu; } dual_par_t;
static double dual_integrand(double t, const void *par) {
    const dual_par_t *dp = (const dual_par_t *)par;
    return qr_dual_pdf(t, dp->fam, dp->nu);
}

double qr_dual_cdf(double r, int fam, double nu) {
    if (fam == FAM_ALD) return Rf_pt(r, 2.0, 1, 0);
    if (fam == FAM_ZVG) return Rf_pt(r, 2.0 * nu, 1, 0);
    if (r == 0.0) return 0.5;
    if (fam == FAM_ZGHST && fabs(nu - 2.0) < 1e-12) {
        double b = 1.0 / M_SQRT2;
        return (r < 0.0) ? 0.5 * exp(r / b) : 1.0 - 0.5 * exp(-r / b);
    }
    double ar = fabs(r);
    dual_par_t dp = { fam, nu };
    double val = gk15_adapt(dual_integrand, &dp, 0.0, ar, 1e-11, 1e-10, 16);
    if (val > 0.5) val = 0.5;
    if (val < 0.0) val = 0.0;
    return (r > 0.0) ? (0.5 + val) : (0.5 - val);
}

double qr_vartheta_p(int fam, double p, double nu) {
    if (fabs(p - 0.5) < 1e-15) return 0.0;
    if (fam == FAM_ALD) return (1.0 - 2.0 * p) / sqrt(2.0 * p * (1.0 - p));
    if (fam == FAM_ZVG) return Rf_qt(1.0 - p, 2.0 * nu, 1, 0);
    if (fam == FAM_ZGHST && fabs(nu - 2.0) < 1e-12) {
        double sgn = (p > 0.5) ? 1.0 : -1.0;
        double mp = (p < 1.0 - p) ? p : (1.0 - p);
        return sgn * log(2.0 * mp) / M_SQRT2;
    }
    double q = (p > 0.5) ? p : (1.0 - p);
    double hi = fmax(0.5, Rf_qnorm5(q, 0.0, 1.0, 1, 0));
    while (qr_dual_cdf(hi, fam, nu) < q && hi < 1e6) hi *= 2.0;
    double lo = 0.0;
    double r = 0.5 * hi;
    for (int it = 0; it < 60; ++it) {
        double fv = qr_dual_cdf(r, fam, nu) - q;
        if (fabs(fv) < 1e-12) break;
        if (fv < 0.0) lo = r; else hi = r;
        double df = qr_dual_pdf(r, fam, nu);
        if (R_FINITE(df) && df > 1e-15) {
            double rn = r - fv / df;
            if (rn > lo && rn < hi) { r = rn; continue; }
        }
        r = 0.5 * (lo + hi);
        if (hi - lo < 1e-12 * (1.0 + r)) break;
    }
    return (p > 0.5) ? -r : r;
}

/* ------------------------------------------------------------------------- */
/* Marginal Z-GH log-density, CDF (anchored at F(0) = p), & implicit weights */
/* ------------------------------------------------------------------------- */
double qr_logpdf_zgh(double y, double mu, double sigma, double p,
                     int fam, double nu, double vt) {
    (void)p;
    double z = (y - mu) / sigma;
    if (fam == FAM_ALD) {
        double a = sqrt(2.0 + vt * vt);
        return -log(a * sigma) + vt * z - a * fabs(z);
    }
    if (fam == FAM_ZVG) {
        double a = sqrt(2.0 * nu + vt * vt);
        double c = log(2.0) + nu * log(nu) - 0.5 * log(2.0 * M_PI) -
                   Rf_lgammafn(nu) - log(sigma);
        double az = fabs(z);
        if (az < 1e-12) {
            if (nu > 0.5) {
                return c + log(0.5) + Rf_lgammafn(nu - 0.5) +
                       (nu - 0.5) * log(2.0) - (2.0 * nu - 1.0) * log(a);
            }
            return 50.0;
        }
        return c + vt * z + (nu - 0.5) * log(az / a) + qr_log_kv(nu - 0.5, a * az);
    }
    if (fam == FAM_ZGHST) {
        if (fabs(vt) < 1e-14) {
            return Rf_dt(z, nu, 1) - log(sigma);
        }
        double hv = 0.5 * nu;
        double a = fabs(vt);
        double ord = 0.5 * (nu + 1.0);
        double c = hv * log(nu) + log(2.0) - 0.5 * log(2.0 * M_PI) -
                   Rf_lgammafn(hv) - hv * log(2.0) - log(sigma);
        double sq = sqrt(nu + z * z);
        return c + vt * z + ord * (log(a) - log(sq)) + qr_log_kv(ord, a * sq);
    }
    double lam, chi, psi;
    qr_gig_prior(fam, nu, &lam, &chi, &psi);
    double s = sqrt(chi * psi);
    double c = 0.5 * lam * (log(psi) - log(chi)) - 0.5 * log(2.0 * M_PI) -
               log(sigma) - qr_log_kv(lam, s);
    double cz = chi + z * z;
    double pt = psi + vt * vt;
    return c + vt * z + 0.5 * (lam - 0.5) * (log(cz) - log(pt)) +
           qr_log_kv(lam - 0.5, sqrt(cz * pt));
}

typedef struct { int fam; double p; double nu; double vt; } zgh_par_t;
static double zgh_pdf_std_integrand(double t, const void *par) {
    const zgh_par_t *zp = (const zgh_par_t *)par;
    double lp = qr_logpdf_zgh(t, 0.0, 1.0, zp->p, zp->fam, zp->nu, zp->vt);
    return (lp < -700.0) ? 0.0 : exp(fmin(lp, 700.0));
}

/* Mass between 0 and z. A single adaptive pass over a very long interval can
 * miss the mass near zero, so the range beyond |z| = 16 is split into panels
 * whose endpoints double. */
static double zgh_mass_from_zero(double z, const zgh_par_t *zp) {
    double sgn = (z > 0.0) ? 1.0 : -1.0;
    double az = fabs(z);
    double lo = 0.0, hi = fmin(az, 16.0), acc = 0.0;
    for (;;) {
        double a = (sgn > 0.0) ? lo : -hi;
        double b = (sgn > 0.0) ? hi : -lo;
        acc += gk15_adapt(zgh_pdf_std_integrand, zp, a, b, 1e-10, 1e-9, 16);
        if (hi >= az) break;
        lo = hi;
        hi = fmin(az, 2.0 * hi);
    }
    return acc;
}

double qr_cdf_zgh_scalar(double z, double p, int fam, double nu, double vt) {
    if (ISNAN(z)) return z;
    if (!R_FINITE(z)) return (z > 0.0) ? 1.0 : 0.0;
    if (z == 0.0) return p;
    if (fam == FAM_ALD) {
        double a = sqrt(2.0 + vt * vt);
        double v = (z < 0.0)
                   ? p * exp(fmax((a + vt) * z, -700.0))
                   : 1.0 - (1.0 - p) * exp(fmax(-(a - vt) * z, -700.0));
        return fmin(fmax(v, 1e-15), 1.0 - 1e-15);
    }
    if (fam == FAM_ZGHST && fabs(p - 0.5) < 1e-14) {
        return fmin(fmax(Rf_pt(z, nu, 1, 0), 1e-15), 1.0 - 1e-15);
    }
    zgh_par_t zp = { fam, p, nu, vt };
    double val;
    if (z > 0.0) {
        val = p + zgh_mass_from_zero(z, &zp);
    } else {
        val = p - zgh_mass_from_zero(z, &zp);
    }
    return fmin(fmax(val, 1e-15), 1.0 - 1e-15);
}

double qr_implicit_weight(double z, int fam, double nu, double vt) {
    double lam, chi, psi;
    qr_gig_prior(fam, nu, &lam, &chi, &psi);
    return qr_gig_moment(lam - 0.5, chi + z * z, psi + vt * vt, -1);
}

/* ------------------------------------------------------------------------- */
/* .Call wrappers exposed to R                                               */
/* ------------------------------------------------------------------------- */
SEXP C_qrmixed_vartheta_p(SEXP s_fam, SEXP s_p, SEXP s_nu) {
    int fam = Rf_asInteger(s_fam);
    int np = LENGTH(s_p), nn = LENGTH(s_nu);
    int n = (np > nn) ? np : nn;
    SEXP out = Rf_protect(Rf_allocVector(REALSXP, n));
    double *po = REAL(out);
    const double *pp = REAL(s_p), *pnu = REAL(s_nu);
    for (int i = 0; i < n; ++i) {
        po[i] = qr_vartheta_p(fam, pp[i % np], pnu[i % nn]);
    }
    Rf_unprotect(1);
    return out;
}

SEXP C_qrmixed_dzgh(SEXP s_y, SEXP s_mu, SEXP s_sigma, SEXP s_p,
                    SEXP s_fam, SEXP s_nu, SEXP s_log) {
    int fam = Rf_asInteger(s_fam);
    double sigma = Rf_asReal(s_sigma);
    double p = Rf_asReal(s_p);
    double nu = Rf_asReal(s_nu);
    int give_log = Rf_asLogical(s_log);
    int ny = LENGTH(s_y), nm = LENGTH(s_mu);
    int n = (ny > nm) ? ny : nm;
    double vt = qr_vartheta_p(fam, p, nu);

    SEXP out = Rf_protect(Rf_allocVector(REALSXP, n));
    double *po = REAL(out);
    const double *py = REAL(s_y), *pm = REAL(s_mu);
    for (int i = 0; i < n; ++i) {
        double z = (py[i % ny] - pm[i % nm]) / sigma;
        double lp = ISNAN(z) ? z : (R_FINITE(z) ?
                    qr_logpdf_zgh(py[i % ny], pm[i % nm], sigma, p, fam, nu, vt) :
                    R_NegInf);
        po[i] = (give_log || ISNAN(lp)) ? lp : ((lp < -700.0) ? 0.0 : exp(fmin(lp, 700.0)));
    }
    Rf_unprotect(1);
    return out;
}

SEXP C_qrmixed_pzgh(SEXP s_q, SEXP s_mu, SEXP s_sigma, SEXP s_p,
                    SEXP s_fam, SEXP s_nu, SEXP s_lower, SEXP s_logp) {
    int fam = Rf_asInteger(s_fam);
    double sigma = Rf_asReal(s_sigma);
    double p = Rf_asReal(s_p);
    double nu = Rf_asReal(s_nu);
    int lower = Rf_asLogical(s_lower);
    int logp = Rf_asLogical(s_logp);
    int nq = LENGTH(s_q), nm = LENGTH(s_mu);
    int n = (nq > nm) ? nq : nm;
    double vt = qr_vartheta_p(fam, p, nu);

    SEXP out = Rf_protect(Rf_allocVector(REALSXP, n));
    double *po = REAL(out);
    const double *pq = REAL(s_q), *pm = REAL(s_mu);
    for (int i = 0; i < n; ++i) {
        double z = (pq[i % nq] - pm[i % nm]) / sigma;
        double F = qr_cdf_zgh_scalar(z, p, fam, nu, vt);
        if (!lower) F = 1.0 - F;
        po[i] = ISNAN(F) ? F : (logp ? log(fmax(F, 1e-300)) : F);
    }
    Rf_unprotect(1);
    return out;
}

SEXP C_qrmixed_rzgh(SEXP s_n, SEXP s_mu, SEXP s_sigma, SEXP s_p,
                    SEXP s_fam, SEXP s_nu) {
    int n = Rf_asInteger(s_n);
    int fam = Rf_asInteger(s_fam);
    double sigma = Rf_asReal(s_sigma);
    double p = Rf_asReal(s_p);
    double nu = Rf_asReal(s_nu);
    int nm = LENGTH(s_mu);
    const double *pm = REAL(s_mu);
    double lam, chi, psi;
    qr_gig_prior(fam, nu, &lam, &chi, &psi);
    double vt = qr_vartheta_p(fam, p, nu);

    SEXP out = Rf_protect(Rf_allocVector(REALSXP, n));
    double *po = REAL(out);
    GetRNGstate();
    for (int i = 0; i < n; ++i) {
        double w = qr_rgig_one(lam, chi, psi);
        double z = norm_rand();
        po[i] = pm[i % nm] + sigma * (vt * w + sqrt(w) * z);
        if ((i & 4095) == 4095) {
            PutRNGstate();
            R_CheckUserInterrupt();
            GetRNGstate();
        }
    }
    PutRNGstate();
    Rf_unprotect(1);
    return out;
}

SEXP C_qrmixed_weights(SEXP s_z, SEXP s_p, SEXP s_fam, SEXP s_nu) {
    int fam = Rf_asInteger(s_fam);
    double p = Rf_asReal(s_p);
    double nu = Rf_asReal(s_nu);
    int n = LENGTH(s_z);
    double vt = qr_vartheta_p(fam, p, nu);
    const double *pz = REAL(s_z);
    SEXP out = Rf_protect(Rf_allocVector(REALSXP, n));
    double *po = REAL(out);
    for (int i = 0; i < n; ++i) {
        po[i] = qr_implicit_weight(pz[i], fam, nu, vt);
    }
    Rf_unprotect(1);
    return out;
}

SEXP C_qrmixed_gig_moment(SEXP s_lam, SEXP s_chi, SEXP s_psi, SEXP s_k) {
    double lam = Rf_asReal(s_lam);
    int k = Rf_asInteger(s_k);
    int nc = LENGTH(s_chi), np = LENGTH(s_psi);
    int n = (nc > np) ? nc : np;
    const double *pc = REAL(s_chi), *pp = REAL(s_psi);
    SEXP out = Rf_protect(Rf_allocVector(REALSXP, n));
    double *po = REAL(out);
    for (int i = 0; i < n; ++i) {
        po[i] = qr_gig_moment(lam, pc[i % nc], pp[i % np], k);
    }
    Rf_unprotect(1);
    return out;
}
