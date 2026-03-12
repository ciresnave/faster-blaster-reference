/* sgerqf - RQ factorization (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL FBR_EXPORT void sgerqf_(int *m, int *n, float *a, int *lda, float *tau,
                           float *work, int *lwork, int *info) {
    (void)m; (void)n; (void)a; (void)lda; (void)tau; (void)work; (void)lwork;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}

