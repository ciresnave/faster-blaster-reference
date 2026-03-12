#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations for referenced functions */
FBR_EXPORT int ssytrd_ref(char uplo, int n, float *a, int lda, float *d, float *e, float *tau, float *work, int lwork, int *info);
FBR_EXPORT int steqr_ref(char compz, int n, float *d, float *e, float *z, int ldz, float *work, int *info);
FBR_EXPORT int sormtr_ref(char side, char uplo, char trans, int m, int n, const float *a, int lda, const float *tau,
               float *c, int ldc, float *work, int lwork, int *info);

/* SSYEV - Driver routine for symmetric eigenvalue decomposition (single precision) */
FBR_EXPORT int ssyev_ref(char jobz, char uplo, int n, float *a, int lda, float *w, float *work, int lwork, int *info)
{
    int i, j, k;
    float *e = NULL;
    float *tau = NULL;
    float *z = NULL;
    float *tau_work = NULL;
    int iwork;
    int status;

    *info = 0;

    /* Query or fixed workspace allocation */
    if (lwork < n) {
        *info = -7;
        return *info;
    }

    /* Allocate workspace from caller's work array */
    e = work;
    tau = work + n;
    if (jobz == 'V' || jobz == 'v') {
        z = a;
        tau_work = work + 2*n;
    } else {
        tau_work = work + n;
    }

    /* Step 1: Reduce to tridiagonal (SYTRD) */
    status = ssytrd_ref(uplo, n, a, lda, w, e, tau, tau_work, lwork - 2*n, &iwork);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 2: Solve tridiagonal problem (STEQR) */
    if (jobz == 'V' || jobz == 'v') {
        status = steqr_ref('V', n, w, e, a, lda, tau_work, &iwork);
    } else {
        status = steqr_ref('N', n, w, e, a, lda, tau_work, &iwork);
    }
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 3: Apply back transformation (ORMTR) */
    if (jobz == 'V' || jobz == 'v') {
        status = sormtr_ref('L', uplo, 'N', n, n, a, lda, tau, a, lda, tau_work, lwork - 2*n, &iwork);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    return 0;
}


