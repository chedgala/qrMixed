/*
 * Pure C99 Generalized Inverse Gaussian (GIG) exact O(1) random variate
 * generator using R's RNG (unif_rand / norm_rand), implementing Hormann &
 * Leydold (2014), Statistics and Computing 24:547-557, with the uniform O(1)
 * 3-piece envelope bounds x0 = 0.5 * beta, xs = 2.0 / beta.
 */

#include "qrmixed_internal.h"

static inline double gig_unif_pos(void) {
    double u = unif_rand();
    if (u <= 0.0) u = 1e-16;
    if (u >= 1.0) u = 1.0 - 1e-16;
    return u;
}

static inline double gig_g(double x, double lam, double omega) {
    return (lam - 1.0) * log(x) - 0.5 * omega * (x + 1.0 / x);
}

static inline double gig_g_diff(double x, double xm, double lam, double omega) {
    return (lam - 1.0) * log(x / xm)
           - 0.5 * omega * (x - xm) * (x * xm - 1.0) / (x * xm);
}

static double gig_mode(double lam, double omega) {
    double lm1 = lam - 1.0;
    double r = sqrt(lm1 * lm1 + omega * omega);
    return (lm1 >= 0.0) ? (lm1 + r) / omega : omega / (r - lm1);
}

static double gig_rou_shift(double lam, double omega) {
    double xm = gig_mode(lam, omega);
    double a = -(2.0 * (lam + 1.0) / omega + xm);
    double b = 2.0 * (lam - 1.0) * xm / omega - 1.0;
    double c = xm;
    double p = b - a * a / 3.0;
    double q = (2.0 * a * a * a) / 27.0 - (a * b) / 3.0 + c;
    double denom = 2.0 * sqrt(fmax(-(p * p * p) / 27.0, 1e-300));
    double arg = fmax(-1.0, fmin(1.0, -q / denom));
    double fi = acos(arg);
    double fak = 2.0 * sqrt(fmax(-p / 3.0, 0.0));
    double y_plus  = fak * cos(fi / 3.0) - a / 3.0;
    double y_minus = fak * cos(fi / 3.0 + 4.0 * M_PI / 3.0) - a / 3.0;
    if (!(y_minus > 0.0 && y_minus < xm)) y_minus = 1e-12 * xm;
    if (!(y_plus > xm)) y_plus = 2.0 * xm;

    double v_minus = (y_minus - xm) * exp(0.5 * gig_g_diff(y_minus, xm, lam, omega));
    double v_plus  = (y_plus - xm)  * exp(0.5 * gig_g_diff(y_plus, xm, lam, omega));
    for (int attempt = 0; attempt < 10000; ++attempt) {
        double u = gig_unif_pos();
        double v = v_minus + (v_plus - v_minus) * unif_rand();
        double x = v / u + xm;
        if (x > 0.0 && R_FINITE(x) &&
            2.0 * log(u) <= gig_g_diff(x, xm, lam, omega)) {
            return x;
        }
    }
    return (xm > 0.0 && R_FINITE(xm)) ? xm : 1.0;
}

static double gig_rou_noshift(double lam, double omega) {
    double lp1 = lam + 1.0;
    double xm = gig_mode(lam, omega);
    double m_plus = (lp1 + sqrt(lp1 * lp1 + omega * omega)) / omega;
    double v_max = m_plus * exp(0.5 * gig_g_diff(m_plus, xm, lam, omega));
    for (int attempt = 0; attempt < 10000; ++attempt) {
        double u = gig_unif_pos();
        double v = v_max * unif_rand();
        double x = v / u;
        if (x > 0.0 && R_FINITE(x) &&
            2.0 * log(u) <= gig_g_diff(x, xm, lam, omega)) {
            return x;
        }
    }
    return (xm > 0.0 && R_FINITE(xm)) ? xm : 1.0;
}

static double gig_newapproach(double lam, double omega) {
    if (lam >= 1.0 || omega >= 1.0) {
        return gig_rou_noshift(lam, omega);
    }
    /* Uniform O(1) envelope bounds with zero 1/(1 - lam) pole */
    double r = 0.5 * omega;
    double x0 = 0.5 * omega;
    double xs = 2.0 / omega;

    double A1 = pow(x0, lam + 1.0) * (1.0 / r) * exp(-r / x0);
    double e_om = exp(-omega);
    double A2 = (lam > 1e-12) ? e_om * (pow(xs, lam) - pow(x0, lam)) / lam
                              : e_om * log(xs / x0);
    double A3 = pow(xs, lam - 1.0) * (1.0 / r) * exp(-r * xs);
    double Atot = A1 + A2 + A3;

    for (int attempt = 0; attempt < 10000; ++attempt) {
        double u = Atot * unif_rand();
        double x, log_qx;
        if (u < A1) {
            double v = gig_unif_pos();
            x = 1.0 / (1.0 / x0 - (1.0 / r) * log(v));
            log_qx = (lam + 1.0) * log(x0) - 2.0 * log(x) - r / x;
        } else if (u < A1 + A2) {
            double v = unif_rand();
            if (lam > 1e-12) {
                double x0l = pow(x0, lam);
                double xsl = pow(xs, lam);
                x = pow(x0l + v * (xsl - x0l), 1.0 / lam);
            } else {
                x = x0 * pow(xs / x0, v);
            }
            log_qx = -omega + (lam - 1.0) * log(x);
        } else {
            double v = gig_unif_pos();
            x = xs - (1.0 / r) * log(v);
            log_qx = (lam - 1.0) * log(xs) - r * x;
        }
        double log_fx = gig_g(x, lam, omega);
        if (x > 0.0 && R_FINITE(x) &&
            log(gig_unif_pos()) <= log_fx - log_qx) {
            return x;
        }
    }
    double xm = gig_mode(lam, omega);
    return (xm > 0.0 && R_FINITE(xm)) ? xm : 1.0;
}

double qr_rgig_one(double lam, double chi, double psi) {
    if (!R_FINITE(lam) || ISNAN(chi) || ISNAN(psi)) return R_NaN;

    /* Boundary cases: Gamma and Inverse-Gamma via R's rgamma(shape, scale) */
    if (chi <= 0.0) {
        if (lam <= 0.0 || psi <= 0.0) return R_NaN;
        if (!R_FINITE(psi)) psi = 1e16;
        return Rf_rgamma(lam, 2.0 / psi);
    }
    if (psi <= 0.0) {
        if (lam >= 0.0 || chi <= 0.0) return R_NaN;
        if (!R_FINITE(chi)) chi = 1e16;
        double g = Rf_rgamma(-lam, 1.0);
        if (g <= 1e-300) g = 1e-300;
        return (0.5 * chi) / g;
    }

    if (!R_FINITE(chi)) chi = 1e16;
    if (!R_FINITE(psi)) psi = 1e16;

    int swap = 0;
    double abs_lam = lam;
    if (lam < 0.0) {
        swap = 1;
        abs_lam = -lam;
    }

    double omega = sqrt(chi * psi);
    double alpha = sqrt(chi / psi);
    if (!R_FINITE(alpha) || alpha <= 0.0) return R_NaN;
    double x;

    if (!R_FINITE(omega) || omega > 1e6) {
        /* Large-omega log-normal asymptotic around the mode prevents
         * cubic-root overflow and cancellation in RoU envelopes. */
        double om_c = (!R_FINITE(omega) || omega > 1e16) ? 1e16 : omega;
        double xm = gig_mode(abs_lam, om_c);
        if (!(xm > 0.0 && R_FINITE(xm))) xm = 1.0;
        double sd_log = 1.0 / sqrt(fmax(om_c, 1.0));
        x = xm * exp(norm_rand() * sd_log);
        if (!(x > 0.0 && R_FINITE(x))) x = xm;
        return swap ? (alpha / x) : (alpha * x);
    }

    if (abs_lam >= 1.0 || omega >= 1.0) {
        if (abs_lam > 1.5 || omega > 1.5) {
            x = gig_rou_shift(abs_lam, omega);
        } else {
            x = gig_rou_noshift(abs_lam, omega);
        }
    } else {
        x = gig_newapproach(abs_lam, omega);
    }

    return swap ? (alpha / x) : (alpha * x);
}

SEXP C_qrmixed_rgig(SEXP s_n, SEXP s_lam, SEXP s_chi, SEXP s_psi) {
    int n = Rf_asInteger(s_n);
    if (n < 0) Rf_error("'n' must be non-negative.");
    int n_lam = LENGTH(s_lam), n_chi = LENGTH(s_chi), n_psi = LENGTH(s_psi);
    if (n_lam < 1 || n_chi < 1 || n_psi < 1) {
        Rf_error("'lam', 'chi', and 'psi' must be non-empty.");
    }
    const double *lam = REAL(s_lam);
    const double *chi = REAL(s_chi);
    const double *psi = REAL(s_psi);

    SEXP out = Rf_protect(Rf_allocVector(REALSXP, n));
    double *p_out = REAL(out);
    GetRNGstate();
    for (int i = 0; i < n; ++i) {
        p_out[i] = qr_rgig_one(lam[i % n_lam], chi[i % n_chi], psi[i % n_psi]);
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
