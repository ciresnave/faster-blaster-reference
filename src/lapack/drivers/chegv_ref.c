#include "../include/complex_math_builtins.h"
#include "../../../include/complex_math_builtins.h"

/* Forward declarations */
int cpotrf_ref(char uplo, int n, float _Complex *a, int lda, int *info);
int ctrsm_ref(char side, char uplo, char transa, char diag, int m, int n, float _Complex alpha, const float _Complex *a, int lda,
              float _Complex *b, int ldb);
int chetrd_ref(char uplo, int n, float _Complex *a, int lda, float *d, float *e, float _Complex *tau, float _Complex *work, int lwork, int *info);
int steqr_ref(char compz, int n, float *d, float *e, float *z, int ldz, float *work, int *info);
int cunmtr_ref(char side, char uplo, char trans, int m, int n, float _Complex *a, int lda, const float _Complex *tau,
               float _Complex *c, int ldc, float _Complex *work, int lwork, int *info);

/* CHEGV - Generalized hermitian eigenvalue problem solver (complex single precision) */
int chegv_ref(int itype, char jobz, char uplo, int n, float _Complex *a, int lda, float _Complex *b, int ldb, float *w,
              float _Complex *work, int lwork, float *rwork, int *info)
{
    int i, j, k;
    float *e = NULL;
    float _Complex *tau = NULL;
    float _Complex *work_temp = NULL;
    int iwork;
    int status;
    float _Complex alpha = (float _Complex){1.0f, 0.0f};
    float _Complex beta = (float _Complex){-0.5f, 0.0f};

    *info = 0;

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
    status = cpotrf_ref(uplo, n, b, ldb, &iwork);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 2: Transform generalized to standard eigenvalue problem */
    /* Compute A = L^{-H} * A * L^{-1} (if itype==1) */
    if (itype == 1) {
        /* Solve L*X = A^H for X => A = (X^H)^H = X^H*L^{-1} */
        ctrsm_ref('L', uplo, 'C', 'N', n, n, alpha, b, ldb, a, lda);
        ctrsm_ref('R', uplo, 'N', 'N', n, n, alpha, b, ldb, a, lda);
    }

    /* Allocate workspace */
    e = rwork;
    tau = work;
    work_temp = work + n;

    /* Step 3: Reduce to tridiagonal form (CHETRD) */
    status = chetrd_ref(uplo, n, a, lda, w, e, tau, work_temp, lwork - n, &iwork);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 4: Solve tridiagonal problem (STEQR) */
    if (jobz == 'V' || jobz == 'v') {
        float *z_float = (float *)a;
        float *z_work = (float *)(work_temp);
        status = steqr_ref('V', n, w, e, z_float, lda, z_work, &iwork);
    } else {
        float *z_work = (float *)(work_temp);
        status = steqr_ref('N', n, w, e, (float *)a, lda, z_work, &iwork);
    }
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 5: Back transform eigenvectors (CUNMTR) */
    if (jobz == 'V' || jobz == 'v') {
        status = cunmtr_ref('L', uplo, 'N', n, n, a, lda, tau, a, lda, work_temp, lwork - n, &iwork);
        if (status != 0) {
            *info = status;
            return *info;
        }

        /* Step 6: Transform back eigenvectors Z = L^{-1}*Z */
        if (itype == 1) {
            ctrsm_ref('L', uplo, 'N', 'N', n, n, alpha, b, ldb, a, lda);
        }
    }

    return 0;
}


