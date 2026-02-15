/* dsytrd - Symmetric tridiagonal reduction (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void dsytrd_(char *uplo, int *n, double *a, int *lda, double *d,
                           double *e, double *tau, double *work, int *lwork, int *info) {
    (void)uplo; (void)n; (void)a; (void)lda; (void)d; (void)e;
    (void)tau; (void)work; (void)lwork;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}
