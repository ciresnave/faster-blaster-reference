#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
FBR_EXPORT int cpotrf_ref(char uplo, int n, float _Complex *a, int lda, int *info);
FBR_EXPORT int ctrsm_ref(char side, char uplo, char transa, char diag, int m, int n, float _Complex alpha, const float _Complex *a, int lda,
              float _Complex *b, int ldb);
FBR_EXPORT int chetrd_ref(char uplo, int n, float _Complex *a, int lda, float *d, float *e, float _Complex *tau, float _Complex *work, int lwork, int *info);
FBR_EXPORT int steqr_ref(char compz, int n, float *d, float *e, float *z, int ldz, float *work, int *info);
FBR_EXPORT int cunmtr_ref(char side, char uplo, char trans, int m, int n, float _Complex *a, int lda, const float _Complex *tau,
               float _Complex *c, int ldc, float _Complex *work, int lwork, int *info);

/* CHEGVD - Divide-and-conquer generalized hermitian eigenvalue solver (complex single) */
FBR_EXPORT int chegvd_ref(int itype, char jobz, char uplo, int n, float _Complex *a, int lda, float _Complex *b, int ldb, float *w,
               float _Complex *work, int lwork, float *rwork, int lrwork, int *iwork, int liwork, int *info)
{
    int i, j, k;
    float *e = NULL;
    float _Complex *tau = NULL;
    float _Complex *work_temp = NULL;
    int iwork_temp;
    int status;
    float _Complex alpha;

    *info = 0;
    *(float *)&alpha = 1.0;
    *((float *)&alpha + 1) = 0.0;

    if ((itype < 1 || itype > 3) || (jobz != 'N' && jobz != 'V') || (uplo != 'U' && uplo != 'L')) {
        *info = -1;
        return *info;
    }

    if (lwork < 2*n) {
        *info = -9;
        return *info;
    }

    status = cpotrf_ref(uplo, n, b, ldb, &iwork_temp);
    if (status != 0) {
        *info = status;
        return *info;
    }

    if (itype == 1) {
        ctrsm_ref('L', uplo, 'C', 'N', n, n, alpha, b, ldb, a, lda);
        ctrsm_ref('R', uplo, 'N', 'N', n, n, alpha, b, ldb, a, lda);
    }

    e = rwork;
    tau = work;
    work_temp = work + n;

    status = chetrd_ref(uplo, n, a, lda, w, e, tau, work_temp, lwork - n, &iwork_temp);
    if (status != 0) {
        *info = status;
        return *info;
    }

    if (jobz == 'V' || jobz == 'v') {
        float *z_float = (float *)a;
        float *z_work = (float *)(work_temp);
        status = steqr_ref('V', n, w, e, z_float, lda, z_work, &iwork_temp);
    } else {
        float *z_work = (float *)(work_temp);
        status = steqr_ref('N', n, w, e, (float *)a, lda, z_work, &iwork_temp);
    }
    if (status != 0) {
        *info = status;
        return *info;
    }

    if (jobz == 'V' || jobz == 'v') {
        status = cunmtr_ref('L', uplo, 'N', n, n, a, lda, tau, a, lda, work_temp, lwork - n, &iwork_temp);
        if (status != 0) {
            *info = status;
            return *info;
        }

        if (itype == 1) {
            ctrsm_ref('L', uplo, 'N', 'N', n, n, alpha, b, ldb, a, lda);
        }
    }

    return 0;
}


