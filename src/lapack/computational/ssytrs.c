/* ssytrs - Solve symmetric system (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL FBR_EXPORT void ssytrs_(char *uplo, int *n, int *nrhs, float *a, int *lda,
                           int *ipiv, float *b, int *ldb, int *info) {
    (void)uplo; (void)n; (void)nrhs; (void)a; (void)lda; (void)ipiv; (void)b; (void)ldb;
    if (info != NULL) *info = -999;
}

