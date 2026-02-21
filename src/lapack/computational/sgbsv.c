/* sgbsv - General banded system solver (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void sgbsv_(int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab,
                          int *ipiv, float *b, int *ldb, int *info) {
    (void)n; (void)kl; (void)ku; (void)nrhs; (void)ab; (void)ldab;
    (void)ipiv; (void)b; (void)ldb;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}

