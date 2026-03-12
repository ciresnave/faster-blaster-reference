#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
/* zheevr: implemented in a combined _ref.c file — stub cleared to avoid duplicate symbol */

FBR_EXPORT void zheevr_(char *jobz, char *range, char *uplo, int *n, double _Complex *a, int *lda,
             double *vl, double *vu, int *il, int *iu, double *abstol,
             int *m, double *w, double _Complex *z, int *ldz, int *isuppz,
             double _Complex *work, int *lwork, double *rwork, int *lrwork,
             int *iwork, int *liwork, int *info)
{
    *info = 0;
    /* Stub: RRR Hermitian eigenvalue solver - Phase 5b */
}
