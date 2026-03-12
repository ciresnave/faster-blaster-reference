#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
FBR_EXPORT int chetrd_ref(char uplo, int n, float _Complex *a, int lda, float *d, float *e, float _Complex *tau, float _Complex *work, int lwork, int *info);
FBR_EXPORT int steqr_ref(char compz, int n, float *d, float *e, float *z, int ldz, float *work, int *info);
FBR_EXPORT int cunmtr_ref(char side, char uplo, char trans, int m, int n, float _Complex *a, int lda, const float _Complex *tau,
               float _Complex *c, int ldc, float _Complex *work, int lwork, int *info);

/* CHEEVD - Divide and conquer Hermitian eigenvalue solver (complex single precision) */
FBR_EXPORT int cheevd_ref(char jobz, char uplo, int n, float _Complex *a, int lda, float *w, float _Complex *work, int lwork, int *info)
{
    int i, j, k;
    float *e = NULL;
    float _Complex *tau = NULL;
    float _Complex *z = NULL;
    float _Complex *tau_work = NULL;
    float *work_r = NULL;
    int iwork;
    int status;

    *info = 0;

    /* Validate input */
    if ((jobz != 'N' && jobz != 'V') || (uplo != 'U' && uplo != 'L')) {
        *info = -1;
        return *info;
    }

    if (lwork < n) {
        *info = -7;
        return *info;
    }

    /* Allocate workspace */
    e = (float *)(work + 2*n);
    tau = work;
    if (jobz == 'V' || jobz == 'v') {
        z = a;
        tau_work = work + n;
    } else {
        tau_work = work + n;
    }

    /* Step 1: Reduce to tridiagonal form using CHETRD */
    status = chetrd_ref(uplo, n, a, lda, w, e, tau, tau_work, lwork - n, &iwork);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 2: Solve tridiagonal problem using divide-and-conquer QR iteration (STEQR) */
    /* Note: STEQR uses QR iteration; true D&C would use RRR algorithm */
    if (jobz == 'V' || jobz == 'v') {
        float *z_float = (float *)a;
        float *z_work = (float *)(tau_work);
        
        status = steqr_ref('V', n, w, e, z_float, lda, z_work, &iwork);
    } else {
        float *z_work = (float *)(tau_work);
        status = steqr_ref('N', n, w, e, (float *)a, lda, z_work, &iwork);
    }
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 3: Back transform eigenvectors using CUNMTR */
    if (jobz == 'V' || jobz == 'v') {
        status = cunmtr_ref('L', uplo, 'N', n, n, a, lda, tau, a, lda, tau_work, lwork - n, &iwork);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    return 0;
}


