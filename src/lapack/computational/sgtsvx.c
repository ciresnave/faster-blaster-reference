/* sgtsvx - Tridiagonal system solver with refinement (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL FBR_EXPORT void sgtsvx_(char *fact, char *trans, int *n, int *nrhs,
                           float *dl, float *d, float *du, float *dlf,
                           float *df, float *duf, float *du2, int *ipiv,
                           float *b, int *ldb, float *x, int *ldx,
                           float *rcond, float *ferr, float *berr,
                           float *work, int *iwork, int *info) {
    (void)fact; (void)trans; (void)n; (void)nrhs; (void)dl; (void)d;
    (void)du; (void)dlf; (void)df; (void)duf; (void)du2; (void)ipiv;
    (void)b; (void)ldb; (void)x; (void)ldx; (void)rcond; (void)ferr;
    (void)berr; (void)work; (void)iwork;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}

