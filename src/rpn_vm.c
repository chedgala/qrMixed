/*
 * Pure C99 Reverse Polish Notation (RPN) bytecode virtual machine for
 * evaluating arbitrary nonlinear model expressions and their symbolic
 * Jacobians with zero R callbacks.
 */

#include "qrmixed_internal.h"

#define BC_STACK_MAX 256

double qr_eval_bc_one(const int *ops, const int *args, int n_ops,
                      const double *consts, double x,
                      const double *fixed, int k,
                      const double *random, int q,
                      const double *covar, int nc, int j, int ni) {
    double st[BC_STACK_MAX];
    int sp = 0;
    for (int i = 0; i < n_ops; ++i) {
        int op = ops[i];
        int arg = args[i];
        switch (op) {
        case 1: /* const */
            if (sp >= BC_STACK_MAX) return R_NaN;
            st[sp++] = consts[arg];
            break;
        case 2: /* x */
            if (sp >= BC_STACK_MAX) return R_NaN;
            st[sp++] = x;
            break;
        case 3: /* fixed[arg] */
            if (sp >= BC_STACK_MAX || arg < 0 || arg >= k) return R_NaN;
            st[sp++] = fixed[arg];
            break;
        case 4: /* random[arg] */
            if (sp >= BC_STACK_MAX || arg < 0 || arg >= q) return R_NaN;
            st[sp++] = random[arg];
            break;
        case 5: /* covar[j, arg] (column-major ni x nc) */
            if (sp >= BC_STACK_MAX || arg < 0 || arg >= nc) return R_NaN;
            st[sp++] = covar[j + arg * ni];
            break;
        case 10: /* + */
            if (sp < 2) return R_NaN;
            st[sp - 2] = st[sp - 2] + st[sp - 1];
            --sp;
            break;
        case 11: /* - */
            if (sp < 2) return R_NaN;
            st[sp - 2] = st[sp - 2] - st[sp - 1];
            --sp;
            break;
        case 12: /* * */
            if (sp < 2) return R_NaN;
            st[sp - 2] = st[sp - 2] * st[sp - 1];
            --sp;
            break;
        case 13: /* / */
            if (sp < 2) return R_NaN;
            st[sp - 2] = st[sp - 2] / st[sp - 1];
            --sp;
            break;
        case 14: /* ^ */
            if (sp < 2) return R_NaN;
            st[sp - 2] = pow(st[sp - 2], st[sp - 1]);
            --sp;
            break;
        case 15: /* unary - */
            if (sp < 1) return R_NaN;
            st[sp - 1] = -st[sp - 1];
            break;
        case 20: /* exp */
            if (sp < 1) return R_NaN;
            st[sp - 1] = exp(st[sp - 1]);
            break;
        case 21: /* log */
            if (sp < 1) return R_NaN;
            st[sp - 1] = log(st[sp - 1]);
            break;
        case 22: /* log(a, base) */
            if (sp < 2) return R_NaN;
            st[sp - 2] = log(st[sp - 2]) / log(st[sp - 1]);
            --sp;
            break;
        case 23: /* sinh */
            if (sp < 1) return R_NaN;
            st[sp - 1] = sinh(st[sp - 1]);
            break;
        case 24: /* cosh */
            if (sp < 1) return R_NaN;
            st[sp - 1] = cosh(st[sp - 1]);
            break;
        case 25: /* sqrt */
            if (sp < 1) return R_NaN;
            st[sp - 1] = sqrt(st[sp - 1]);
            break;
        case 26: /* pnorm */
            if (sp < 1) return R_NaN;
            st[sp - 1] = Rf_pnorm5(st[sp - 1], 0.0, 1.0, 1, 0);
            break;
        case 27: /* dnorm */
            if (sp < 1) return R_NaN;
            st[sp - 1] = Rf_dnorm4(st[sp - 1], 0.0, 1.0, 0);
            break;
        case 28: /* asin */
            if (sp < 1) return R_NaN;
            st[sp - 1] = asin(st[sp - 1]);
            break;
        case 29: /* acos */
            if (sp < 1) return R_NaN;
            st[sp - 1] = acos(st[sp - 1]);
            break;
        case 30: /* atan */
            if (sp < 1) return R_NaN;
            st[sp - 1] = atan(st[sp - 1]);
            break;
        case 31: /* lgamma */
            if (sp < 1) return R_NaN;
            st[sp - 1] = Rf_lgammafn(st[sp - 1]);
            break;
        case 32: /* digamma */
            if (sp < 1) return R_NaN;
            st[sp - 1] = Rf_digamma(st[sp - 1]);
            break;
        case 33: /* trigamma */
            if (sp < 1) return R_NaN;
            st[sp - 1] = Rf_trigamma(st[sp - 1]);
            break;
        case 34: /* psigamma(x) */
            if (sp < 1) return R_NaN;
            st[sp - 1] = Rf_digamma(st[sp - 1]);
            break;
        case 35: /* psigamma(x, deriv) */
            if (sp < 2) return R_NaN;
            st[sp - 2] = Rf_psigamma(st[sp - 2], st[sp - 1]);
            --sp;
            break;
        case 36: /* sin */
            if (sp < 1) return R_NaN;
            st[sp - 1] = sin(st[sp - 1]);
            break;
        case 37: /* cos */
            if (sp < 1) return R_NaN;
            st[sp - 1] = cos(st[sp - 1]);
            break;
        case 38: /* tan */
            if (sp < 1) return R_NaN;
            st[sp - 1] = tan(st[sp - 1]);
            break;
        case 39: /* gamma */
            if (sp < 1) return R_NaN;
            st[sp - 1] = Rf_gammafn(st[sp - 1]);
            break;
        default:
            return R_NaN;
        }
    }
    return (sp == 1) ? st[0] : R_NaN;
}

void qr_eval_bc_subj(const qr_bc_t *bc, const double *xi, int ni,
                     const double *cov_i, int nc,
                     const double *fixed, int k,
                     const double *random, int q,
                     double *out) {
    for (int j = 0; j < ni; ++j) {
        out[j] = qr_eval_bc_one(bc->ops, bc->args, bc->n_ops, bc->consts,
                                xi[j], fixed, k, random, q, cov_i, nc, j, ni);
    }
}

/* Output out is row-major (ni x n_out): out[j * n_out + r] */
void qr_eval_jac_subj(const qr_jac_bc_t *jbc, const double *xi, int ni,
                      const double *cov_i, int nc,
                      const double *fixed, int k,
                      const double *random, int q,
                      double *out) {
    int n_out = jbc->n_out;
    for (int r = 0; r < n_out; ++r) {
        int o0 = jbc->op_starts[r];
        int o1 = jbc->op_starts[r + 1];
        int c0 = jbc->const_starts[r];
        int n_ops_r = o1 - o0;
        for (int j = 0; j < ni; ++j) {
            out[j * n_out + r] = qr_eval_bc_one(
                jbc->ops + o0, jbc->args + o0, n_ops_r, jbc->consts + c0,
                xi[j], fixed, k, random, q, cov_i, nc, j, ni);
        }
    }
}

SEXP C_qrmixed_eval_bc(SEXP s_x, SEXP s_fixed, SEXP s_random, SEXP s_covar,
                       SEXP s_nc, SEXP s_ops, SEXP s_args, SEXP s_consts) {
    int n = LENGTH(s_x);
    int k = LENGTH(s_fixed);
    int q = LENGTH(s_random);
    int nc = Rf_asInteger(s_nc);
    qr_bc_t bc;
    bc.n_ops = LENGTH(s_ops);
    bc.ops = INTEGER(s_ops);
    bc.args = INTEGER(s_args);
    bc.consts = REAL(s_consts);
    bc.n_consts = LENGTH(s_consts);

    const double *cov_p = (nc > 0) ? REAL(s_covar) : NULL;
    SEXP out = Rf_protect(Rf_allocVector(REALSXP, n));
    qr_eval_bc_subj(&bc, REAL(s_x), n, cov_p, nc, REAL(s_fixed), k,
                    REAL(s_random), q, REAL(out));
    Rf_unprotect(1);
    return out;
}
