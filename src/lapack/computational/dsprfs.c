/* dsprfs - Refine solution for packed symmetric system (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL FBR_EXPORT void dsprfs_(char *uplo, int *n, int *nrhs, double *ap,
                           double *afp, int *ipiv, double *b, int *ldb,
                           double *x, int *ldx, double *ferr, double *berr,
                           double *work, int *iwork, int *info) {
    (void)uplo; (void)n; (void)nrhs; (void)ap; (void)afp; (void)ipiv;
    (void)b; (void)ldb; (void)x; (void)ldx; (void)ferr; (void)berr;
    (void)work; (void)iwork;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}

