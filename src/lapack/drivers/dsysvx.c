#include <fbr_export.h>
/* dsysvx: implemented in a combined _ref.c file — stub cleared to avoid duplicate symbol */

FBR_EXPORT void dsysvx_(char *fact, char *uplo, int *n, int *nrhs,
             double *a, int *lda, double *af, int *ldaf, int *ipiv,
             double *b, int *ldb, double *x, int *ldx,
             double *rcond, double *ferr, double *berr,
             double *work, int *lwork, int *iwork, int *info)
{
    /* Phase 5b: Expert symmetric solver with condition estimation
     * Requires: Full LDL^T factorization, condition number computation, error bounds
     * Deferred to Phase 5b
     */
}
