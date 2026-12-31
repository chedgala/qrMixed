#include "qrmixed_internal.h"
#include <R_ext/Rdynload.h>

static const R_CallMethodDef CallEntries[] = {
    {"C_qrmixed_rgig",       (DL_FUNC) &C_qrmixed_rgig,        4},
    {"C_qrmixed_vartheta_p", (DL_FUNC) &C_qrmixed_vartheta_p,  3},
    {"C_qrmixed_dzgh",       (DL_FUNC) &C_qrmixed_dzgh,        7},
    {"C_qrmixed_pzgh",       (DL_FUNC) &C_qrmixed_pzgh,        8},
    {"C_qrmixed_rzgh",       (DL_FUNC) &C_qrmixed_rzgh,        6},
    {"C_qrmixed_weights",    (DL_FUNC) &C_qrmixed_weights,     4},
    {"C_qrmixed_gig_moment", (DL_FUNC) &C_qrmixed_gig_moment,  4},
    {"C_qrmixed_eval_bc",    (DL_FUNC) &C_qrmixed_eval_bc,     8},
    {"C_qrmixed_saem_lmm",   (DL_FUNC) &C_qrmixed_saem_lmm,   20},
    {"C_qrmixed_saem_nlmm",  (DL_FUNC) &C_qrmixed_saem_nlmm,  27},
    {NULL, NULL, 0}
};

void R_init_qrMixed(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
