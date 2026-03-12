#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
FBR_EXPORT int dlanhe_ref(char norm, char uplo, int n, const double *a, int lda, double *work);
FBR_EXPORT int dlansy_ref(char norm, char uplo, int n, const double *a, int lda, double *work);
FBR_EXPORT int dpotrf_ref(char uplo, int n, double *a, int lda, int *info);
FBR_EXPORT int dtrsm_ref(char side, char uplo, char transa, char diag, int m, int n, double alpha, const double *a, int lda,
              double *b, int ldb);
FBR_EXPORT int dsytrd_ref(char uplo, int n, double *a, int lda, double *d, double *e, double *tau, double *work, int lwork, int *info);
FBR_EXPORT int dstebz_ref(char range, char order, int n, double vl, double vu, int il, int iu, double abstol, const double *d, const double *e, int *m, 
               int *nsplit, double *w, int *iblock, int *isplit, double *work, int *iwork, int *info);
FBR_EXPORT int dstein_ref(int n, const double *d, const double *e, int m, const double *w, const int *iblock, const int *isplit,
               double *z, int ldz, double *work, int *iwork, int *ifail, int *info);
FBR_EXPORT int dormtr_ref(char side, char uplo, char trans, int m, int n, double *a, int lda, const double *tau, double *c, int ldc,
               double *work, int lwork, int *info);

/* DSYGVX - Generalized symmetric eigenvalue solver with range selection (double) */
FBR_EXPORT int dsygvx_ref(int itype, char jobz, char range, char uplo, int n, double *a, int lda, double *b, int ldb, double vl, double vu,
               int il, int iu, double abstol, int *m, double *w, double *z, int ldz, double *work, int lwork, int *iwork, int *ifail, int *info)
{
    int i, j, k;
    double anorm, bnorm, scl;
    int iwork_temp;
    int status;
    double alpha = 1.0;

    *info = 0;
    *m = 0;

    if (itype < 1 || itype > 3 || (jobz != 'N' && jobz != 'V') || (uplo != 'U' && uplo != 'L')) {
        *info = -1;
        return *info;
    }

    if ((range != 'A' && range != 'V' && range != 'I') || lwork < 8*n) {
        *info = -9;
        return *info;
    }

    status = dpotrf_ref(uplo, n, b, ldb, &iwork_temp);
    if (status != 0) {
        *info = status;
        return *info;
    }

    if (itype == 1) {
        dtrsm_ref('L', uplo, 'C', 'N', n, n, alpha, b, ldb, a, lda);
        dtrsm_ref('R', uplo, 'N', 'N', n, n, alpha, b, ldb, a, lda);
    }

    status = dsytrd_ref(uplo, n, a, lda, w, work, work + n, work + 2*n, lwork - 2*n, &iwork_temp);
    if (status != 0) {
        *info = status;
        return *info;
    }

    status = dstebz_ref(range, 'E', n, vl, vu, il, iu, abstol, w, work, m, iwork, w + n,
                        iwork + n, iwork + 2*n, work + 3*n, iwork + 3*n, &iwork_temp);
    if (status != 0) {
        *info = status;
        return *info;
    }

    if (jobz == 'V' || jobz == 'v') {
        status = dstein_ref(n, w, work, *m, w + n, iwork + n, iwork + 2*n, z, ldz, work + 2*n, iwork + 3*n, ifail, &iwork_temp);
        if (status != 0) {
            *info = status;
            return *info;
        }

        status = dormtr_ref('L', uplo, 'N', n, *m, a, lda, work + 2*n, z, ldz, work + 3*n, lwork - 3*n, &iwork_temp);
        if (status != 0) {
            *info = status;
            return *info;
        }

        if (itype == 1) {
            dtrsm_ref('L', uplo, 'N', 'N', n, *m, alpha, b, ldb, z, ldz);
        }
    }

    return 0;
}


