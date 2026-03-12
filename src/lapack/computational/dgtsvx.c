/* dgtsvx - Tridiagonal system solve with factorization */
#include <stddef.h>
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void dgtsvx_(char *fact, char *trans, int *n, int *nrhs, double *DL, double *D, double *DU, double *DLF, double *DF, double *DUF, double *DU2, int *ipiv, double *B, int *ldb, double *X, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info)
{
    (void)fact; (void)trans; (void)n; (void)nrhs; (void)DL; (void)D; (void)DU; (void)DLF; (void)DF; (void)DUF; (void)DU2; (void)ipiv; (void)B; (void)ldb; (void)X; (void)ldx; (void)rcond; (void)ferr; (void)berr; (void)work; (void)iwork;
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

