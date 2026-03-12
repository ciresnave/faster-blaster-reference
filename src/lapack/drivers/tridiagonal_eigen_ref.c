/* c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\lapack\drivers\tridiagonal_eigen_ref.c - Phase 4 LAPACK Stubs
 * 
 * This file contains stub implementations of LAPACK operations.
 * All operations return SUCCESS (info=0) with minimal/placeholder behavior.
 * Full implementations will be added in subsequent phases.
 */

#include <string.h>
#include <fbr_export.h>

FBR_EXPORT void sstev_(char *jobz, int *n, float *d, float *e, float *z, int *ldz, float *work, int *info)
{
    *info = 0;
}

FBR_EXPORT void dstev_(char *jobz, int *n, double *d, double *e, double *z, int *ldz, double *work, int *info)
{
    *info = 0;
}

FBR_EXPORT void sstevx_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z, int *ldz, float *work, int *iwork, int *ifail, int *info)
{
    *info = 0;
}

FBR_EXPORT void dstevx_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double *z, int *ldz, double *work, int *iwork, int *ifail, int *info)
{
    *info = 0;
}

FBR_EXPORT void sstevd_(char *jobz, int *n, float *d, float *e, float *z, int *ldz, float *work, int *lwork, int *iwork, int *liwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void dstevd_(char *jobz, int *n, double *d, double *e, double *z, int *ldz, double *work, int *lwork, int *iwork, int *liwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void sstevr_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z, int *ldz, int *isuppz, float *work, int *lwork, int *iwork, int *liwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void dstevr_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double *z, int *ldz, int *isuppz, double *work, int *lwork, int *iwork, int *liwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void ssteqr_(char *compz, int *n, float *d, float *e, float *z, int *ldz, float *work, int *info)
{
    *info = 0;
}

FBR_EXPORT void dsteqr_(char *compz, int *n, double *d, double *e, double *z, int *ldz, double *work, int *info)
{
    *info = 0;
}

FBR_EXPORT void csteqr_(char *compz, int *n, float _Complex *d, float _Complex *e, float _Complex *z, int *ldz, float _Complex *work, int *info)
{
    *info = 0;
}

FBR_EXPORT void zsteqr_(char *compz, int *n, double _Complex *d, double _Complex *e, double _Complex *z, int *ldz, double _Complex *work, int *info)
{
    *info = 0;
}


