#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
FBR_EXPORT int zpotrf_ref(char uplo, int n, double _Complex *a, int lda, int *info);
FBR_EXPORT int ztrsm_ref(char side, char uplo, char transa, char diag, int m, int n, double _Complex alpha, const double _Complex *a, int lda,
              double _Complex *b, int ldb);
FBR_EXPORT int zhetrd_ref(char uplo, int n, double _Complex *a, int lda, double *d, double *e, double _Complex *tau, double _Complex *work, int lwork, int *info);
FBR_EXPORT int dstebz_ref(char range, char order, int n, double vl, double vu, int il, int iu, double abstol, const double *d, const double *e, int *m, 
               int *nsplit, double *w, int *iblock, int *isplit, double *work, int *iwork, int *info);
FBR_EXPORT int dstein_ref(int n, const double *d, const double *e, int m, const double *w, const int *iblock, const int *isplit,
               double *z, int ldz, double *work, int *iwork, int *ifail, int *info);
FBR_EXPORT int zunmtr_ref(char side, char uplo, char trans, int m, int n, double _Complex *a, int lda, const double _Complex *tau,
               double _Complex *c, int ldc, double _Complex *work, int lwork, int *info);

/* ZHEGVX - Generalized Hermitian eigenvalue solver with range selection (complex double) */
FBR_EXPORT int zhegvx_ref(int itype, char jobz, char range, char uplo, int n, double _Complex *a, int lda, double _Complex *b, int ldb, double vl, double vu,
               int il, int iu, double abstol, int *m, double *w, double _Complex *z, int ldz, double _Complex *work, int lwork, double *rwork,
               int *iwork, int *ifail, int *info)
{
    int i, j, k;
    double anorm, bnorm, scl;
    int iwork_temp;
    int status;
    double _Complex alpha;

    *info = 0;
    *m = 0;

    *(double *)&alpha = 1.0;
    *((double *)&alpha + 1) = 0.0;

    if (itype < 1 || itype > 3 || (jobz != 'N' && jobz != 'V') || (uplo != 'U' && uplo != 'L')) {
        *info = -1;
        return *info;
    }

    if ((range != 'A' && range != 'V' && range != 'I') || lwork < 8*n) {
        *info = -9;
        return *info;
    }

    status = zpotrf_ref(uplo, n, b, ldb, &iwork_temp);
    if (status != 0) {
        *info = status;
        return *info;
    }

    if (itype == 1) {
        ztrsm_ref('L', uplo, 'C', 'N', n, n, alpha, b, ldb, a, lda);
        ztrsm_ref('R', uplo, 'N', 'N', n, n, alpha, b, ldb, a, lda);
    }

    status = zhetrd_ref(uplo, n, a, lda, w, (double *)work, work + n, work + 2*n, lwork - 2*n, &iwork_temp);
    if (status != 0) {
        *info = status;
        return *info;
    }

    status = dstebz_ref(range, 'E', n, vl, vu, il, iu, abstol, w, (double *)work, m, iwork, w + n, 
                        (int *)work + n, (int *)work + 2*n, (double *)work + 3*n, iwork + n, &iwork_temp);
    if (status != 0) {
        *info = status;
        return *info;
    }

    if (jobz == 'V' || jobz == 'v') {
        status = dstein_ref(n, w, (double *)work, *m, w + n, iwork, (int *)work + n, 
                           (double *)z, ldz, (double *)work + 2*n, iwork + n, ifail, &iwork_temp);
        if (status != 0) {
            *info = status;
            return *info;
        }

        status = zunmtr_ref('L', uplo, 'N', n, *m, a, lda, work + 2*n, z, ldz, work + 3*n, lwork - 3*n, &iwork_temp);
        if (status != 0) {
            *info = status;
            return *info;
        }

        if (itype == 1) {
            ztrsm_ref('L', uplo, 'N', 'N', n, *m, alpha, b, ldb, z, ldz);
        }
    }

    return 0;
}


