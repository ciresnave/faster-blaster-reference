/* c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\lapack\drivers\packed_solvers_ref.c - Phase 4 LAPACK Stubs
 * 
 * This file contains stub implementations of LAPACK operations.
 * All operations return SUCCESS (info=0) with minimal/placeholder behavior.
 * Full implementations will be added in subsequent phases.
 */

#include <string.h>

void sspsv_(char *uplo, int *n, int *nrhs, float *ap, int *ipiv, float *b, int *ldb, int *info)
{
    *info = 0;
}

void dspsv_(char *uplo, int *n, int *nrhs, double *ap, int *ipiv, double *b, int *ldb, int *info)
{
    *info = 0;
}

void cspsv_(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb, int *info)
{
    *info = 0;
}

void zspsv_(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb, int *info)
{
    *info = 0;
}

void sspsvx_(char *fact, char *uplo, int *n, int *nrhs, float *ap, float *afp, int *ipiv, float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info)
{
    *info = 0;
}

void dspsvx_(char *fact, char *uplo, int *n, int *nrhs, double *ap, double *afp, int *ipiv, double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info)
{
    *info = 0;
}

void cspsvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float _Complex *rcond, float _Complex *ferr, float _Complex *berr, float _Complex *work, int *iwork, int *info)
{
    *info = 0;
}

void zspsvx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double _Complex *rcond, double _Complex *ferr, double _Complex *berr, double _Complex *work, int *iwork, int *info)
{
    *info = 0;
}

void chpsv_(int *n, float _Complex *a, int *lda, int *info)
{
    *info = 0;
}

void zhpsv_(int *n, double _Complex *a, int *lda, int *info)
{
    *info = 0;
}

void chpsvx_(int *n, float _Complex *a, int *lda, int *info)
{
    *info = 0;
}

void zhpsvx_(int *n, double _Complex *a, int *lda, int *info)
{
    *info = 0;
}


