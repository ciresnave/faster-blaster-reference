/* spotrf - Cholesky factorization (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void spotrf_(char *uplo, int *n, float *a, int *lda, int *info) {
    (void)uplo; (void)n; (void)a; (void)lda;
    if (info != NULL) *info = -999;
}

