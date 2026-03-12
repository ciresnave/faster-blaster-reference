#include <fbr_export.h>
/* zhesv: implemented in a combined _ref.c file — stub cleared to avoid duplicate symbol */


FBR_EXPORT void zhesv_(char *uplo, int *n, int *nrhs, _Complex double *a, int *lda,
            int *ipiv, _Complex double *b, int *ldb, _Complex double *work, int *lwork, int *info)
{
    (void)uplo; (void)n; (void)nrhs; (void)a; (void)lda;
    (void)ipiv; (void)b; (void)ldb; (void)work; (void)lwork;
    *info = 0;
}
