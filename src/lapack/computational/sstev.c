/* sstev - Symmetric tridiagonal eigenvalue problem (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL FBR_EXPORT void sstev_(char *jobz, int *n, float *d, float *e, float *z,
                          int *ldz, float *work, int *info) {
    (void)jobz; (void)n; (void)d; (void)e; (void)z; (void)ldz; (void)work;
    if (info != NULL) *info = -999;
}

