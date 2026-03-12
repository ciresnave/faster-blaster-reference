/* packed_solvers_ref.c - Complex symmetric packed expert solver stubs.
 *
 * sspsv_, dspsv_, cspsv_, zspsv_, sspsvx_, dspsvx_,
 * chpsv_, zhpsv_, chpsvx_, zhpsvx_ are implemented in spsv_ref.c.
 *
 * Only cspsvx_ and zspsvx_ (complex symmetric packed expert) are stubbed here.
 */

#include <string.h>
#include <fbr_export.h>

FBR_EXPORT void cspsvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float _Complex *rcond, float _Complex *ferr, float _Complex *berr, float _Complex *work, int *iwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void zspsvx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double _Complex *rcond, double _Complex *ferr, double _Complex *berr, double _Complex *work, int *iwork, int *info)
{
    *info = 0;
}
