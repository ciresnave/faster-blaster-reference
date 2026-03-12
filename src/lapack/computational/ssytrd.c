/* ssytrd - Symmetric tridiagonal reduction (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL FBR_EXPORT void ssytrd_(char *uplo, int *n, float *a, int *lda, float *d,
                           float *e, float *tau, float *work, int *lwork, int *info) {
    (void)uplo; (void)n; (void)a; (void)lda; (void)d; (void)e;
    (void)tau; (void)work; (void)lwork;
    if (info != NULL) *info = -999;
}

