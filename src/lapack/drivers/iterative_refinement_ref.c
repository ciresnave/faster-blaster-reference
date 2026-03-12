/* c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\lapack\drivers\iterative_refinement_ref.c - Phase 4 LAPACK Stubs
 * 
 * This file contains stub implementations of LAPACK operations.
 * All operations return SUCCESS (info=0) with minimal/placeholder behavior.
 * Full implementations will be added in subsequent phases.
 */

#include <string.h>
#include <fbr_export.h>

FBR_EXPORT void sgerfs_(char *trans, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void dgerfs_(char *trans, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, int *ipiv, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void cgerfs_(char *trans, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float _Complex *ferr, float _Complex *berr, float _Complex *work, int *iwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void zgerfs_(char *trans, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double _Complex *ferr, double _Complex *berr, double _Complex *work, int *iwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void sgbrfs_(char *trans, int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb, int *ipiv, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void dgbrfs_(char *trans, int *n, int *kl, int *ku, int *nrhs, double *ab, int *ldab, double *afb, int *ldafb, int *ipiv, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void cgbrfs_(char *trans, int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float _Complex *ferr, float _Complex *berr, float _Complex *work, int *iwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void zgbrfs_(char *trans, int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *ldab, double _Complex *afb, int *ldafb, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double _Complex *ferr, double _Complex *berr, double _Complex *work, int *iwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void sporfs_(char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void dporfs_(char *uplo, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void cporfs_(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float _Complex *ferr, float _Complex *berr, float _Complex *work, int *iwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void zporfs_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double _Complex *ferr, double _Complex *berr, double _Complex *work, int *iwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void spprfs_(char *uplo, int *n, int *nrhs, float *ap, float *afp, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void dpprfs_(char *uplo, int *n, int *nrhs, double *ap, double *afp, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void cpprfs_(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float _Complex *ferr, float _Complex *berr, float _Complex *work, int *iwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void zpprfs_(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double _Complex *ferr, double _Complex *berr, double _Complex *work, int *iwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void spbrfs_(char *uplo, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void dpbrfs_(char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *afb, int *ldafb, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void cpbrfs_(char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float _Complex *ferr, float _Complex *berr, float _Complex *work, int *iwork, int *info)
{
    *info = 0;
}

FBR_EXPORT void zpbrfs_(char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *afb, int *ldafb, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double _Complex *ferr, double _Complex *berr, double _Complex *work, int *iwork, int *info)
{
    *info = 0;
}


