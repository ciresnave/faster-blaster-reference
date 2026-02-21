#include "../include/complex_math_builtins.h"
/* Forward declarations */
int zpotrf_ref(char uplo, int n, double _Complex *a, int lda, int *info);
int ztrsm_ref(char side, char uplo, char transa, char diag, int m, int n, double _Complex alpha, const double _Complex *a, int lda,
              double _Complex *b, int ldb);
int zhetrd_ref(char uplo, int n, double _Complex *a, int lda, double *d, double *e, double _Complex *tau, double _Complex *work, int lwork, int *info);
int dteqr_ref(char compz, int n, double *d, double *e, double *z, int ldz, double *work, int *info);
int zunmtr_ref(char side, char uplo, char trans, int m, int n, double _Complex *a, int lda, const double _Complex *tau,
               double _Complex *c, int ldc, double _Complex *work, int lwork, int *info);

/* ZHEGV - Generalized hermitian eigenvalue problem solver (complex double precision) */
int zhegv_ref(int itype, char jobz, char uplo, int n, double _Complex *a, int lda, double _Complex *b, int ldb, double *w,
              double _Complex *work, int lwork, double *rwork, int *info)
{
    int i, j, k;
    double *e = NULL;
    double _Complex *tau = NULL;
    double _Complex *work_temp = NULL;
    int iwork;
    int status;
    double _Complex alpha;
    double _Complex beta;

    *info = 0;

    /* Initialize complex scalars */
    *(double *)&alpha = 1.0;
    *((double *)&alpha + 1) = 0.0;
    *(double *)&beta = -0.5;
    *((double *)&beta + 1) = 0.0;

    /* Validate input */
    if ((itype < 1 || itype > 3) || (jobz != 'N' && jobz != 'V') || (uplo != 'U' && uplo != 'L')) {
        *info = -1;
        return *info;
    }

    if (lwork < 2*n) {
        *info = -9;
        return *info;
    }

    /* Step 1: Cholesky decomposition of B */
    status = zpotrf_ref(uplo, n, b, ldb, &iwork);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 2: Transform generalized to standard eigenvalue problem */
    /* Compute A = L^{-H} * A * L^{-1} (if itype==1) */
    if (itype == 1) {
        /* Solve L*X = A^H for X => A = (X^H)^H = X^H*L^{-1} */
        ztrsm_ref('L', uplo, 'C', 'N', n, n, alpha, b, ldb, a, lda);
        ztrsm_ref('R', uplo, 'N', 'N', n, n, alpha, b, ldb, a, lda);
    }

    /* Allocate workspace */
    e = rwork;
    tau = work;
    work_temp = work + n;

    /* Step 3: Reduce to tridiagonal form (ZHETRD) */
    status = zhetrd_ref(uplo, n, a, lda, w, e, tau, work_temp, lwork - n, &iwork);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 4: Solve tridiagonal problem (DTEQR) */
    if (jobz == 'V' || jobz == 'v') {
        double *z_double = (double *)a;
        double *z_work = (double *)(work_temp);
        status = dteqr_ref('V', n, w, e, z_double, lda, z_work, &iwork);
    } else {
        double *z_work = (double *)(work_temp);
        status = dteqr_ref('N', n, w, e, (double *)a, lda, z_work, &iwork);
    }
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 5: Back transform eigenvectors (ZUNMTR) */
    if (jobz == 'V' || jobz == 'v') {
        status = zunmtr_ref('L', uplo, 'N', n, n, a, lda, tau, a, lda, work_temp, lwork - n, &iwork);
        if (status != 0) {
            *info = status;
            return *info;
        }

        /* Step 6: Transform back eigenvectors Z = L^{-1}*Z */
        if (itype == 1) {
            ztrsm_ref('L', uplo, 'N', 'N', n, n, alpha, b, ldb, a, lda);
        }
    }

    return 0;
}


