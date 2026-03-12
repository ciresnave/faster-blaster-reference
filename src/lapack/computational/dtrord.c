/* dtrord - Reorder Schur factorization (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL FBR_EXPORT void dtrord_(char *compq, int *select, int *n, double *t, int *ldt,
                           double *q, int *ldq, double *wr, double *wi,
                           int *m, double *work, int *info) {
    (void)compq; (void)select; (void)n; (void)t; (void)ldt;
    (void)q; (void)ldq; (void)wr; (void)wi; (void)m; (void)work;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}

