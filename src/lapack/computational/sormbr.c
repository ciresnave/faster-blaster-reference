/* sormbr - Apply orthogonal matrix from bidiagonal (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL FBR_EXPORT void sormbr_(char *vect, char *side, char *trans,
                           int *m, int *n, int *k, float *a, int *lda,
                           float *tau, float *c, int *ldc, float *work,
                           int *lwork, int *info) {
    (void)vect; (void)side; (void)trans; (void)m; (void)n; (void)k;
    (void)a; (void)lda; (void)tau; (void)c; (void)ldc; (void)work; (void)lwork;
    if (info != NULL) *info = -999;
}

