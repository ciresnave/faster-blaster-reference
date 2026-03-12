/* c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\lapack\drivers\eigenvalue_refinement_ref.c - Phase 4 LAPACK Stubs
 * 
 * This file contains stub implementations of LAPACK operations.
 * All operations return SUCCESS (info=0) with minimal/placeholder behavior.
 * Full implementations will be added in subsequent phases.
 */

#include <string.h>
#include <fbr_export.h>

FBR_EXPORT void shseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *w, float *z, int *ldz, float *work, int *lwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void dhseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *w, double *z, int *ldz, double *work, int *lwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void chseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, float _Complex *h, int *ldh, float _Complex *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void zhseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double _Complex *h, int *ldh, double _Complex *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void strevc_(char *side, char *howmny, int *select, int *n, float *t, int *ldt, float *vl, int *ldvl, float *vr, int *ldvr, int *mm, int *m, float *work, int *info)
{
    *info = 0;
}

FBR_EXPORT void dtrevc_(char *side, char *howmny, int *select, int *n, double *t, int *ldt, double *vl, int *ldvl, double *vr, int *ldvr, int *mm, int *m, double *work, int *info)
{
    *info = 0;
}

FBR_EXPORT void ctrevc_(char *side, char *howmny, int *select, int *n, float _Complex *t, int *ldt, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr, int *mm, int *m, float _Complex *work, int *info)
{
    *info = 0;
}

FBR_EXPORT void ztrevc_(char *side, char *howmny, int *select, int *n, double _Complex *t, int *ldt, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr, int *mm, int *m, double _Complex *work, int *info)
{
    *info = 0;
}

FBR_EXPORT void strexc_(char *compz, int *n, float *t, int *ldt, float *q, int *ldq, int *ifst, int *ilst, float *work, int *info)
{
    *info = 0;
}

FBR_EXPORT void dtrexc_(char *compz, int *n, double *t, int *ldt, double *q, int *ldq, int *ifst, int *ilst, double *work, int *info)
{
    *info = 0;
}

FBR_EXPORT void ctrexc_(char *compz, int *n, float _Complex *t, int *ldt, float _Complex *q, int *ldq, int *ifst, int *ilst, float _Complex *work, int *info)
{
    *info = 0;
}

FBR_EXPORT void ztrexc_(char *compz, int *n, double _Complex *t, int *ldt, double _Complex *q, int *ldq, int *ifst, int *ilst, double _Complex *work, int *info)
{
    *info = 0;
}

/* dhseqr: no-underscore C alias for Fortran-convention dhseqr_ */
FBR_EXPORT void dhseqr(char *job, char *compz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *w, double *z, int *ldz, double *work, int *lwork, int *info) {
    dhseqr_(job, compz, n, ilo, ihi, h, ldh, w, z, ldz, work, lwork, info);
}

/* shseqr: no-underscore C alias for Fortran-convention shseqr_ */
FBR_EXPORT void shseqr(char *job, char *compz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *w, float *z, int *ldz, float *work, int *lwork, int *info) {
    shseqr_(job, compz, n, ilo, ihi, h, ldh, w, z, ldz, work, lwork, info);
}
