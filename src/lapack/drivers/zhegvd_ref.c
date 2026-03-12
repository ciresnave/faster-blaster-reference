#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
FBR_EXPORT int zpotrf_ref(char uplo, int n, double _Complex *a, int lda, int *info);
FBR_EXPORT int ztrsm_ref(char side, char uplo, char transa, char diag, int m, int n, double _Complex alpha, const double _Complex *a, int lda,
              double _Complex *b, int ldb);
FBR_EXPORT int zhetrd_ref(char uplo, int n, double _Complex *a, int lda, double *d, double *e, double _Complex *tau, double _Complex *work, int lwork, int *info);
FBR_EXPORT int dteqr_ref(char compz, int n, double *d, double *e, double *z, int ldz, double *work, int *info);
FBR_EXPORT int zunmtr_ref(char side, char uplo, char trans, int m, int n, double _Complex *a, int lda, const double _Complex *tau,
               double _Complex *c, int ldc, double _Complex *work, int lwork, int *info);

/* ZHEGVD - Divide-and-conquer generalized hermitian eigenvalue solver (complex double) */
FBR_EXPORT int zhegvd_ref(int itype, char jobz, char uplo, int n, double _Complex *a, int lda, double _Complex *b, int ldb, double *w,
               double _Complex *work, int lwork, double *rwork, int lrwork, int *iwork, int liwork, int *info)
{
    int i, j, k;
    double *e = NULL;
    double _Complex *tau = NULL;
    double _Complex *work_temp = NULL;
    int iwork_temp;
    int status;
    double _Complex alpha;

    *info = 0;
    *(double *)&alpha = 1.0;
    *((double *)&alpha + 1) = 0.0;

    if ((itype < 1 || itype > 3) || (jobz != 'N' && jobz != 'V') || (uplo != 'U' && uplo != 'L')) {
        *info = -1;
        return *info;
    }

    if (lwork < 2*n) {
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

    e = rwork;
    tau = work;
    work_temp = work + n;

    status = zhetrd_ref(uplo, n, a, lda, w, e, tau, work_temp, lwork - n, &iwork_temp);
    if (status != 0) {
        *info = status;
        return *info;
    }

    if (jobz == 'V' || jobz == 'v') {
        double *z_double = (double *)a;
        double *z_work = (double *)(work_temp);
        status = dteqr_ref('V', n, w, e, z_double, lda, z_work, &iwork_temp);
    } else {
        double *z_work = (double *)(work_temp);
        status = dteqr_ref('N', n, w, e, (double *)a, lda, z_work, &iwork_temp);
    }
    if (status != 0) {
        *info = status;
        return *info;
    }

    if (jobz == 'V' || jobz == 'v') {
        status = zunmtr_ref('L', uplo, 'N', n, n, a, lda, tau, a, lda, work_temp, lwork - n, &iwork_temp);
        if (status != 0) {
            *info = status;
            return *info;
        }

        if (itype == 1) {
            ztrsm_ref('L', uplo, 'N', 'N', n, n, alpha, b, ldb, a, lda);
        }
    }

    return 0;
}


