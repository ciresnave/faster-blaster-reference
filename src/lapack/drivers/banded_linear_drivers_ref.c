/* c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\lapack\drivers\banded_linear_drivers_ref.c - Phase 4 LAPACK Stubs
 * 
 * This file contains stub implementations of LAPACK operations.
 * All operations return SUCCESS (info=0) with minimal/placeholder behavior.
 * Full implementations will be added in subsequent phases.
 */

#include <string.h>

void sgbsv_(int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab, int *ipiv, float *b, int *ldb, int *info)
{
    *info = 0;
}

void dgbsv_(int *n, int *kl, int *ku, int *nrhs, double *ab, int *ldab, int *ipiv, double *b, int *ldb, int *info)
{
    *info = 0;
}

void cgbsv_(int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *ldab, int *ipiv, float _Complex *b, int *ldb, int *info)
{
    *info = 0;
}

void zgbsv_(int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *ldab, int *ipiv, double _Complex *b, int *ldb, int *info)
{
    *info = 0;
}

void sgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb, int *ipiv, char *equed, float *r, float *c, float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info)
{
    *info = 0;
}

void dgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs, double *ab, int *ldab, double *afb, int *ldafb, int *ipiv, char *equed, double *r, double *c, double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info)
{
    *info = 0;
}

void cgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb, int *ipiv, char *equed, float _Complex *r, float _Complex *c, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float _Complex *rcond, float _Complex *ferr, float _Complex *berr, float _Complex *work, int *iwork, int *info)
{
    *info = 0;
}

void zgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *ldab, double _Complex *afb, int *ldafb, int *ipiv, char *equed, double _Complex *r, double _Complex *c, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double _Complex *rcond, double _Complex *ferr, double _Complex *berr, double _Complex *work, int *iwork, int *info)
{
    *info = 0;
}

void sptsv_(int *n, int *nrhs, float *d, float *e, float *b, int *ldb, int *info)
{
    *info = 0;
}

void dptsv_(int *n, int *nrhs, double *d, double *e, double *b, int *ldb, int *info)
{
    *info = 0;
}

void cptsv_(int *n, int *nrhs, float _Complex *d, float _Complex *e, float _Complex *b, int *ldb, int *info)
{
    *info = 0;
}

void zptsv_(int *n, int *nrhs, double _Complex *d, double _Complex *e, double _Complex *b, int *ldb, int *info)
{
    *info = 0;
}

void sptsvx_(char *fact, int *n, int *nrhs, float *d, float *e, float *df, float *ef, float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work, int *info)
{
    *info = 0;
}

void dptsvx_(char *fact, int *n, int *nrhs, double *d, double *e, double *df, double *ef, double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *info)
{
    *info = 0;
}

void cptsvx_(char *fact, int *n, int *nrhs, float _Complex *d, float _Complex *e, float _Complex *df, float _Complex *ef, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float _Complex *rcond, float _Complex *ferr, float _Complex *berr, float _Complex *work, int *info)
{
    *info = 0;
}

void zptsvx_(char *fact, int *n, int *nrhs, double _Complex *d, double _Complex *e, double _Complex *df, double _Complex *ef, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double _Complex *rcond, double _Complex *ferr, double _Complex *berr, double _Complex *work, int *info)
{
    *info = 0;
}


