#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
FBR_EXPORT int dpotrf_ref(char uplo, int n, double *a, int lda, int *info);
FBR_EXPORT int dtrsm_ref(char side, char uplo, char transa, char diag, int m, int n, double alpha, const double *a, int lda,
              double *b, int ldb);
FBR_EXPORT int dsytrd_ref(char uplo, int n, double *a, int lda, double *d, double *e, double *tau, double *work, int lwork, int *info);
FBR_EXPORT int dteqr_ref(char compz, int n, double *d, double *e, double *z, int ldz, double *work, int *info);
FBR_EXPORT int dormtr_ref(char side, char uplo, char trans, int m, int n, const double *a, int lda, const double *tau,
               double *c, int ldc, double *work, int lwork, int *info);

/* DSYGVD - Divide-and-conquer generalized symmetric eigenvalue solver (double precision) */
FBR_EXPORT int dsygvd_ref(int itype, char jobz, char uplo, int n, double *a, int lda, double *b, int ldb, double *w,
               double *work, int lwork, int *iwork, int liwork, int *info)
{
    int i, j, k;
    double *e = NULL;
    double *tau = NULL;
    double *work_temp = NULL;
    int iwork_temp;
    int status;
    double alpha = 1.0;

    *info = 0;

    /* Validate input */
    if ((itype < 1 || itype > 3) || (jobz != 'N' && jobz != 'V') || (uplo != 'U' && uplo != 'L')) {
        *info = -1;
        return *info;
    }

    if (lwork < 3*n) {
        *info = -9;
        return *info;
    }

    /* Step 1: Cholesky decomposition of B */
    status = dpotrf_ref(uplo, n, b, ldb, &iwork_temp);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 2: Transform generalized to standard eigenvalue problem */
    if (itype == 1) {
        dtrsm_ref('L', uplo, 'N', 'N', n, n, alpha, b, ldb, a, lda);
        dtrsm_ref('R', uplo, 'T', 'N', n, n, alpha, b, ldb, a, lda);
    }

    /* Allocate workspace */
    e = work;
    tau = work + n;
    work_temp = work + 2*n;

    /* Step 3: Reduce to tridiagonal form (DSYTRD) */
    status = dsytrd_ref(uplo, n, a, lda, w, e, tau, work_temp, lwork - 2*n, &iwork_temp);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 4: Solve tridiagonal problem using divide-and-conquer (DTEQR) */
    if (jobz == 'V' || jobz == 'v') {
        status = dteqr_ref('V', n, w, e, a, lda, work_temp, &iwork_temp);
    } else {
        status = dteqr_ref('N', n, w, e, a, lda, work_temp, &iwork_temp);
    }
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 5: Back transform eigenvectors (DORMTR) */
    if (jobz == 'V' || jobz == 'v') {
        status = dormtr_ref('L', uplo, 'N', n, n, a, lda, tau, a, lda, work_temp, lwork - 2*n, &iwork_temp);
        if (status != 0) {
            *info = status;
            return *info;
        }

        /* Step 6: Transform back eigenvectors */
        if (itype == 1) {
            dtrsm_ref('L', uplo, 'N', 'N', n, n, alpha, b, ldb, a, lda);
        }
    }

    return 0;
}


