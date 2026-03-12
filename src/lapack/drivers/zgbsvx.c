#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
/* zgbsvx: implemented in a combined _ref.c file — stub cleared to avoid duplicate symbol */

FBR_EXPORT void zgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs,
             double _Complex *ab, int *ldab, double _Complex *afb, int *ldafb, int *ipiv,
             char *equed, double *r_vec, double *c_vec, double _Complex *b, int *ldb,
             double _Complex *x, int *ldx, double *rcond, double *ferr, double *berr,
             double _Complex *work, double *rwork, int *iwork, int *info)
{
    *info = 0;
    /* Stub: Complex banded expert solver - Phase 5b */
}
