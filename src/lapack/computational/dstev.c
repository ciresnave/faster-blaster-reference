/* dstev - Symmetric tridiagonal eigenvalue problem (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL FBR_EXPORT void dstev_(char *jobz, int *n, double *d, double *e, double *z,
                          int *ldz, double *work, int *info) {
    (void)jobz; (void)n; (void)d; (void)e; (void)z; (void)ldz; (void)work;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}

