/* sormtr - Apply orthogonal matrix from tridiagonal (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL FBR_EXPORT void sormtr_(char *side, char *uplo, char *trans,
                           int *m, int *n, float *a, int *lda,
                           float *tau, float *c, int *ldc, float *work,
                           int *lwork, int *info) {
    (void)side; (void)uplo; (void)trans; (void)m; (void)n; (void)a; (void)lda;
    (void)tau; (void)c; (void)ldc; (void)work; (void)lwork;
    if (info != NULL) *info = -999;
}

