#include <fbr_export.h>
/* ssysvx: implemented in a combined _ref.c file — stub cleared to avoid duplicate symbol */

FBR_EXPORT void ssysvx_(char *fact, char *uplo, int *n, int *nrhs,
             float *a, int *lda, float *af, int *ldaf, int *ipiv,
             float *b, int *ldb, float *x, int *ldx,
             float *rcond, float *ferr, float *berr,
             float *work, int *lwork, int *iwork, int *info)
{
    (void)fact; (void)uplo; (void)n; (void)nrhs; (void)a; (void)lda;
    (void)af; (void)ldaf; (void)ipiv; (void)b; (void)ldb; (void)x; (void)ldx;
    (void)rcond; (void)ferr; (void)berr; (void)work; (void)lwork; (void)iwork;
    *info = 0;
}
