/* ssptrs - Solve symmetric packed system (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL FBR_EXPORT void ssptrs_(char *uplo, int *n, int *nrhs, float *ap,
                           int *ipiv, float *b, int *ldb, int *info) {
    (void)uplo; (void)n; (void)nrhs; (void)ap; (void)ipiv; (void)b; (void)ldb;
    if (info != NULL) *info = -999;
}

