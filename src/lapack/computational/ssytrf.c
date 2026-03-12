/* ssytrf - Symmetric factorization (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL FBR_EXPORT void ssytrf_(char *uplo, int *n, float *a, int *lda,
                           int *ipiv, float *work, int *lwork, int *info) {
    (void)uplo; (void)n; (void)a; (void)lda; (void)ipiv; (void)work; (void)lwork;
    if (info != NULL) *info = -999;
}

