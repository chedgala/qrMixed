/*
 * Small-matrix positive-definite linear algebra (row-major q x q) and exact
 * Proposition 4 closed-form covariance structure projections.
 */

#include "qrmixed_internal.h"

int qr_chol(const double *A, double *L, int q, double floor_val) {
    double jitter = 0.0;
    for (int attempt = 0; attempt < 6; ++attempt) {
        int ok = 1;
        for (int i = 0; i < q * q; ++i) L[i] = 0.0;
        for (int i = 0; i < q; ++i) {
            for (int j = 0; j <= i; ++j) {
                double s = 0.5 * (A[i * q + j] + A[j * q + i]);
                if (i == j) s += jitter;
                for (int k = 0; k < j; ++k) {
                    s -= L[i * q + k] * L[j * q + k];
                }
                if (i == j) {
                    if (!(s > 0.0) || !R_FINITE(s)) {
                        ok = 0;
                        break;
                    }
                    L[i * q + i] = sqrt(s);
                } else {
                    L[i * q + j] = s / L[j * q + j];
                }
            }
            if (!ok) break;
        }
        if (ok) return 1;
        jitter = (attempt == 0) ? fmax(floor_val, 1e-10) : jitter * 100.0;
    }
    /* Last-resort diagonal fallback */
    for (int i = 0; i < q * q; ++i) L[i] = 0.0;
    for (int i = 0; i < q; ++i) {
        double d = A[i * q + i];
        if (!R_FINITE(d) || d < floor_val) d = floor_val;
        L[i * q + i] = sqrt(d);
    }
    return 0;
}

void qr_solve_L(const double *L, const double *b, double *x, int q) {
    for (int i = 0; i < q; ++i) {
        double s = b[i];
        for (int k = 0; k < i; ++k) s -= L[i * q + k] * x[k];
        x[i] = s / L[i * q + i];
    }
}

void qr_solve_Lt(const double *L, const double *b, double *x, int q) {
    for (int i = q - 1; i >= 0; --i) {
        double s = b[i];
        for (int k = i + 1; k < q; ++k) s -= L[k * q + i] * x[k];
        x[i] = s / L[i * q + i];
    }
}

int qr_solve_spd(const double *A, const double *b, double *x, int q,
                 double *Lbuf, double *tmpbuf, double floor_val) {
    int ok = qr_chol(A, Lbuf, q, floor_val);
    qr_solve_L(Lbuf, b, tmpbuf, q);
    qr_solve_Lt(Lbuf, tmpbuf, x, q);
    return ok;
}

int qr_inv_spd(const double *A, double *Ainv, int q,
               double *Lbuf, double *ebuf, double *tbuf, double floor_val) {
    int ok = qr_chol(A, Lbuf, q, floor_val);
    for (int col = 0; col < q; ++col) {
        for (int i = 0; i < q; ++i) ebuf[i] = (i == col) ? 1.0 : 0.0;
        qr_solve_L(Lbuf, ebuf, tbuf, q);
        qr_solve_Lt(Lbuf, tbuf, ebuf, q);
        for (int i = 0; i < q; ++i) Ainv[i * q + col] = ebuf[i];
    }
    /* Symmetrize */
    for (int i = 0; i < q; ++i) {
        for (int j = i + 1; j < q; ++j) {
            double v = 0.5 * (Ainv[i * q + j] + Ainv[j * q + i]);
            Ainv[i * q + j] = v;
            Ainv[j * q + i] = v;
        }
    }
    return ok;
}

double qr_logdet_L(const double *L, int q) {
    double s = 0.0;
    for (int i = 0; i < q; ++i) s += log(L[i * q + i]);
    return 2.0 * s;
}

/* Exact closed-form M-step projection from Proposition 4 */
void qr_project_cov(const double *S4, double *Psi, int q, int cov_struct,
                    double floor_val) {
    /* Symmetrize and floor diagonals first */
    for (int i = 0; i < q; ++i) {
        for (int j = i; j < q; ++j) {
            double v = 0.5 * (S4[i * q + j] + S4[j * q + i]);
            if (!R_FINITE(v)) v = (i == j) ? floor_val : 0.0;
            if (i == j && v < floor_val) v = floor_val;
            Psi[i * q + j] = v;
            Psi[j * q + i] = v;
        }
    }

    if (cov_struct == COV_SYMM) {
        return;
    }
    if (cov_struct == COV_DIAG) {
        for (int i = 0; i < q; ++i) {
            for (int j = 0; j < q; ++j) {
                if (i != j) Psi[i * q + j] = 0.0;
            }
        }
        return;
    }
    if (cov_struct == COV_IDENT) {
        double tr = 0.0;
        for (int i = 0; i < q; ++i) tr += Psi[i * q + i];
        double psi = fmax(tr / (double)q, floor_val);
        for (int i = 0; i < q; ++i) {
            for (int j = 0; j < q; ++j) {
                Psi[i * q + j] = (i == j) ? psi : 0.0;
            }
        }
        return;
    }
    if (cov_struct == COV_COMPSYMM) {
        if (q == 1) {
            Psi[0] = fmax(Psi[0], floor_val);
            return;
        }
        double tr = 0.0, off = 0.0;
        for (int i = 0; i < q; ++i) {
            tr += Psi[i * q + i];
            for (int j = 0; j < q; ++j) {
                if (i != j) off += Psi[i * q + j];
            }
        }
        double psi = fmax(tr / (double)q, floor_val);
        double gamma = off / (double)(q * (q - 1));
        double lo = -psi / (double)(q - 1) + floor_val;
        double hi = psi - floor_val;
        if (gamma < lo) gamma = lo;
        if (gamma > hi) gamma = hi;
        for (int i = 0; i < q; ++i) {
            for (int j = 0; j < q; ++j) {
                Psi[i * q + j] = (i == j) ? psi : gamma;
            }
        }
    }
}

int qr_cov_n_params(int q, int cov_struct) {
    if (cov_struct == COV_SYMM)     return q * (q + 1) / 2;
    if (cov_struct == COV_DIAG)     return q;
    if (cov_struct == COV_IDENT)    return 1;
    if (cov_struct == COV_COMPSYMM) return (q == 1) ? 1 : 2;
    return q * (q + 1) / 2;
}

void qr_pack_cov_alpha(const double *Psi, int q, int cov_struct, double *alpha) {
    int idx = 0;
    if (cov_struct == COV_SYMM) {
        for (int j = 0; j < q; ++j) {
            for (int l = 0; l <= j; ++l) {
                alpha[idx++] = Psi[j * q + l];
            }
        }
    } else if (cov_struct == COV_DIAG) {
        for (int j = 0; j < q; ++j) alpha[idx++] = Psi[j * q + j];
    } else if (cov_struct == COV_IDENT) {
        double tr = 0.0;
        for (int j = 0; j < q; ++j) tr += Psi[j * q + j];
        alpha[0] = tr / (double)q;
    } else if (cov_struct == COV_COMPSYMM) {
        alpha[0] = Psi[0];
        if (q >= 2) alpha[1] = Psi[1];
    }
}

/*
 * Precompute tr(Psi^-1 E_r) and b^T (Psi^-1 E_r Psi^-1) b = (Psi^-1 b)^T E_r (Psi^-1 b)
 * for Appendix B subject-level complete-data score.
 * work must have length at least q.
 */
void qr_cov_deriv_trace_quad(const double *Psi_inv, const double *b,
                             int q, int cov_struct, double *tr_out,
                             double *quad_out, double *work) {
    for (int i = 0; i < q; ++i) {
        double s = 0.0;
        for (int j = 0; j < q; ++j) s += Psi_inv[i * q + j] * b[j];
        work[i] = s; /* v = Psi^-1 b */
    }
    int r = 0;
    if (cov_struct == COV_SYMM) {
        for (int j = 0; j < q; ++j) {
            for (int l = 0; l <= j; ++l) {
                if (j == l) {
                    if (tr_out)   tr_out[r]   = Psi_inv[j * q + j];
                    if (quad_out) quad_out[r] = work[j] * work[j];
                } else {
                    if (tr_out)   tr_out[r]   = 2.0 * Psi_inv[j * q + l];
                    if (quad_out) quad_out[r] = 2.0 * work[j] * work[l];
                }
                ++r;
            }
        }
    } else if (cov_struct == COV_DIAG) {
        for (int j = 0; j < q; ++j) {
            if (tr_out)   tr_out[j]   = Psi_inv[j * q + j];
            if (quad_out) quad_out[j] = work[j] * work[j];
        }
    } else if (cov_struct == COV_IDENT) {
        double tr = 0.0, qd = 0.0;
        for (int j = 0; j < q; ++j) {
            tr += Psi_inv[j * q + j];
            qd += work[j] * work[j];
        }
        if (tr_out)   tr_out[0]   = tr;
        if (quad_out) quad_out[0] = qd;
    } else if (cov_struct == COV_COMPSYMM) {
        double tr_d = 0.0, qd_d = 0.0;
        for (int j = 0; j < q; ++j) {
            tr_d += Psi_inv[j * q + j];
            qd_d += work[j] * work[j];
        }
        if (tr_out)   tr_out[0]   = tr_d;
        if (quad_out) quad_out[0] = qd_d;
        if (q >= 2) {
            double tr_o = 0.0, qd_o = 0.0;
            for (int j = 0; j < q; ++j) {
                for (int l = 0; l < q; ++l) {
                    if (j != l) {
                        tr_o += Psi_inv[j * q + l];
                        qd_o += work[j] * work[l];
                    }
                }
            }
            if (tr_out)   tr_out[1]   = tr_o;
            if (quad_out) quad_out[1] = qd_o;
        }
    }
}

/* ---- PX-EM re-centering --------------------------------------------------
   b_i ~ N(A_i gamma, Psi) is the expanded model, where column a of A_i has the
   single non-zero entry W[i, a] in row rA[a]. */

/* Upper-left nA x nA block of W'W / n (W is n x ldw, row-major) */
void qr_px_gram(const double *W, int n, int ldw, int nA, double *WtW) {
    for (int a = 0; a < nA; ++a) {
        for (int b = 0; b < nA; ++b) {
            double g = 0.0;
            for (int i = 0; i < n; ++i) g += W[i * ldw + a] * W[i * ldw + b];
            WtW[a * nA + b] = g / (double)n;
        }
    }
}

/* GLS estimate gamma = (sum A_i' Psi^-1 A_i)^-1 sum A_i' Psi^-1 s3_i and the
   subject shifts delta_i = A_i gamma. Returns 0 (no shift) if not finite.
   work has length 2 nA^2 + 2 nA. */
int qr_px_shift(const double *Psi_inv, const double *s3, const double *W,
                const double *WtW, const int *rA, int n, int q, int ldw, int nA,
                double *gam, double *delta, double *work) {
    double *P = work, *L = work + nA * nA;
    double *rhs = L + nA * nA, *tmp = rhs + nA;
    for (int a = 0; a < nA; ++a) {
        double g = 0.0;
        for (int i = 0; i < n; ++i) {
            double pb = 0.0;
            for (int c = 0; c < q; ++c) pb += Psi_inv[rA[a] * q + c] * s3[i * q + c];
            g += W[i * ldw + a] * pb;
        }
        rhs[a] = g / (double)n;
        for (int b = 0; b < nA; ++b) {
            P[a * nA + b] = Psi_inv[rA[a] * q + rA[b]] * WtW[a * nA + b];
        }
    }
    qr_solve_spd(P, rhs, gam, nA, L, tmp, 1e-10);
    for (int a = 0; a < nA; ++a) if (!R_FINITE(gam[a])) return 0;
    memset(delta, 0, (size_t)(n * q) * sizeof(double));
    for (int i = 0; i < n; ++i) {
        for (int a = 0; a < nA; ++a) delta[i * q + rA[a]] += W[i * ldw + a] * gam[a];
    }
    return 1;
}

/* First and second moments of b - delta from those of b (m2 row-major) */
void qr_shift_moments(double *m1, double *m2, const double *delta, int q) {
    for (int a = 0; a < q; ++a) {
        for (int b = 0; b < q; ++b) {
            m2[a * q + b] += -delta[a] * m1[b] - m1[a] * delta[b] + delta[a] * delta[b];
        }
    }
    for (int a = 0; a < q; ++a) m1[a] -= delta[a];
}
