/* dsptrs - Solve symmetric packed system using factorization */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL FBR_EXPORT void dsptrs_(char *uplo, int *n, int *nrhs, double *ap,
                           int *ipiv, double *b, int *ldb, int *info) {
    (void)uplo; (void)n; (void)nrhs; (void)ap; (void)ipiv; (void)b; (void)ldb;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}

