/* strtrs - Triangular solve (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void strtrs_(char *uplo, char *trans, char *diag, int *n, int *nrhs,
                           float *a, int *lda, float *b, int *ldb, int *info) {
    (void)uplo; (void)trans; (void)diag; (void)n; (void)nrhs;
    (void)a; (void)lda; (void)b; (void)ldb;
    if (info != NULL) *info = -999;
}

