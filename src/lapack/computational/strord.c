/* strord - Reorder Schur factorization (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL FBR_EXPORT void strord_(char *compq, int *select, int *n, float *t, int *ldt,
                           float *q, int *ldq, float *wr, float *wi,
                           int *m, float *work, int *info) {
    (void)compq; (void)select; (void)n; (void)t; (void)ldt;
    (void)q; (void)ldq; (void)wr; (void)wi; (void)m; (void)work;
    if (info != NULL) *info = -999;
}

