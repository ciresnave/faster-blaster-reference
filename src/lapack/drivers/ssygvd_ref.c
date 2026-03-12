#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
FBR_EXPORT int spotrf_ref(char uplo, int n, float *a, int lda, int *info);
FBR_EXPORT int strsm_ref(char side, char uplo, char transa, char diag, int m, int n, float alpha, const float *a, int lda,
              float *b, int ldb);
FBR_EXPORT int ssytrd_ref(char uplo, int n, float *a, int lda, float *d, float *e, float *tau, float *work, int lwork, int *info);
FBR_EXPORT int steqr_ref(char compz, int n, float *d, float *e, float *z, int ldz, float *work, int *info);
FBR_EXPORT int sormtr_ref(char side, char uplo, char trans, int m, int n, const float *a, int lda, const float *tau,
               float *c, int ldc, float *work, int lwork, int *info);

/* SSYGVD - Divide-and-conquer generalized symmetric eigenvalue solver (single precision) */
FBR_EXPORT int ssygvd_ref(int itype, char jobz, char uplo, int n, float *a, int lda, float *b, int ldb, float *w,
               float *work, int lwork, int *iwork, int liwork, int *info)
{
    int i, j, k;
    float *e = NULL;
    float *tau = NULL;
    float *work_temp = NULL;
    int iwork_temp;
    int status;
    float alpha = 1.0;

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
    status = spotrf_ref(uplo, n, b, ldb, &iwork_temp);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 2: Transform generalized to standard eigenvalue problem */
    if (itype == 1) {
        strsm_ref('L', uplo, 'N', 'N', n, n, alpha, b, ldb, a, lda);
        strsm_ref('R', uplo, 'T', 'N', n, n, alpha, b, ldb, a, lda);
    }

    /* Allocate workspace */
    e = work;
    tau = work + n;
    work_temp = work + 2*n;

    /* Step 3: Reduce to tridiagonal form (SSYTRD) */
    status = ssytrd_ref(uplo, n, a, lda, w, e, tau, work_temp, lwork - 2*n, &iwork_temp);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 4: Solve tridiagonal problem using divide-and-conquer (STEQR) */
    if (jobz == 'V' || jobz == 'v') {
        status = steqr_ref('V', n, w, e, a, lda, work_temp, &iwork_temp);
    } else {
        status = steqr_ref('N', n, w, e, a, lda, work_temp, &iwork_temp);
    }
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 5: Back transform eigenvectors (SORMTR) */
    if (jobz == 'V' || jobz == 'v') {
        status = sormtr_ref('L', uplo, 'N', n, n, a, lda, tau, a, lda, work_temp, lwork - 2*n, &iwork_temp);
        if (status != 0) {
            *info = status;
            return *info;
        }

        /* Step 6: Transform back eigenvectors */
        if (itype == 1) {
            strsm_ref('L', uplo, 'N', 'N', n, n, alpha, b, ldb, a, lda);
        }
    }

    return 0;
}


