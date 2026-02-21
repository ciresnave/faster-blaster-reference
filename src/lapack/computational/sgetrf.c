/* sgetrf - LU factorization (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void sgetrf_(int *m, int *n, float *a, int *lda,
                           int *ipiv, int *info) {
    (void)m; (void)n; (void)a; (void)lda; (void)ipiv;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}

