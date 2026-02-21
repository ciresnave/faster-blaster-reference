#include "../include/complex_math_builtins.h"
/* Forward declarations */
int dpotrf_ref(char uplo, int n, double *a, int lda, int *info);
int dtrsm_ref(char side, char uplo, char transa, char diag, int m, int n, double alpha, const double *a, int lda,
              double *b, int ldb);
int dsytrd_ref(char uplo, int n, double *a, int lda, double *d, double *e, double *tau, double *work, int lwork, int *info);
int dteqr_ref(char compz, int n, double *d, double *e, double *z, int ldz, double *work, int *info);
int dormtr_ref(char side, char uplo, char trans, int m, int n, const double *a, int lda, const double *tau,
               double *c, int ldc, double *work, int lwork, int *info);

/* DSYGV - Generalized symmetric eigenvalue problem solver (double precision) */
int dsygv_ref(int itype, char jobz, char uplo, int n, double *a, int lda, double *b, int ldb, double *w,
              double *work, int lwork, int *info)
{
    int i, j, k;
    double *e = NULL;
    double *tau = NULL;
    double *work_temp = NULL;
    int iwork;
    int status;
    double alpha = 1.0;
    double beta = -0.5;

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
    status = dpotrf_ref(uplo, n, b, ldb, &iwork);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 2: Transform generalized to standard eigenvalue problem */
    /* Compute A = L^{-T} * A * L^{-1} (if itype==1) */
    if (itype == 1) {
        /* Solve L*X = A^T for X => A = (X^T)^T = X^T*L^{-1} */
        dtrsm_ref('L', uplo, 'N', 'N', n, n, alpha, b, ldb, a, lda);
        dtrsm_ref('R', uplo, 'T', 'N', n, n, alpha, b, ldb, a, lda);
    }

    /* Allocate workspace */
    e = work;
    tau = work + n;
    work_temp = work + 2*n;

    /* Step 3: Reduce to tridiagonal form (DSYTRD) */
    status = dsytrd_ref(uplo, n, a, lda, w, e, tau, work_temp, lwork - 2*n, &iwork);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 4: Solve tridiagonal problem (DTEQR) */
    if (jobz == 'V' || jobz == 'v') {
        status = dteqr_ref('V', n, w, e, a, lda, work_temp, &iwork);
    } else {
        status = dteqr_ref('N', n, w, e, a, lda, work_temp, &iwork);
    }
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 5: Back transform eigenvectors (DORMTR) */
    if (jobz == 'V' || jobz == 'v') {
        status = dormtr_ref('L', uplo, 'N', n, n, a, lda, tau, a, lda, work_temp, lwork - 2*n, &iwork);
        if (status != 0) {
            *info = status;
            return *info;
        }

        /* Step 6: Transform back eigenvectors Z = L^{-1}*Z */
        if (itype == 1) {
            dtrsm_ref('L', uplo, 'N', 'N', n, n, alpha, b, ldb, a, lda);
        }
    }

    return 0;
}


