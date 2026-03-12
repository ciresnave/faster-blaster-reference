/* dsytrs - Solve symmetric system using factorization */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL FBR_EXPORT void dsytrs_(char *uplo, int *n, int *nrhs, double *a, int *lda,
                           int *ipiv, double *b, int *ldb, int *info) {
    (void)uplo; (void)n; (void)nrhs; (void)a; (void)lda; (void)ipiv; (void)b; (void)ldb;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}

