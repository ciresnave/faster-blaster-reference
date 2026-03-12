#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations for referenced functions */
FBR_EXPORT int chetrd_ref(char uplo, int n, float _Complex *a, int lda, float *d, float *e, float _Complex *tau, float _Complex *work, int lwork, int *info);
FBR_EXPORT int steqr_ref(char compz, int n, float *d, float *e, float *z, int ldz, float *work, int *info);
FBR_EXPORT int cunmtr_ref(char side, char uplo, char trans, int m, int n, float _Complex *a, int lda, const float _Complex *tau,
               float _Complex *c, int ldc, float _Complex *work, int lwork, int *info);

/* CHEEV - Driver routine for Hermitian eigenvalue decomposition (complex single precision) */
FBR_EXPORT int cheev_ref(char jobz, char uplo, int n, float _Complex *a, int lda, float *w, float _Complex *work, int lwork, int *info)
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

    /* Query or fixed workspace allocation */
    if (lwork < n) {
        *info = -7;
        return *info;
    }

    /* Allocate workspace from caller's work array */
    /* Real workspace for eigenvalues and tridiagonal */
    e = (float *)(work + 2*n);
    
    tau = work;
    if (jobz == 'V' || jobz == 'v') {
        z = a;
        tau_work = work + n;
    } else {
        tau_work = work + n;
    }

    /* Step 1: Reduce to tridiagonal (CHETRD) */
    status = chetrd_ref(uplo, n, a, lda, w, e, tau, tau_work, lwork - n, &iwork);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 2: Solve tridiagonal problem (STEQR) */
    /* Convert complex eigenvector matrix to float for STEQR */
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

    /* Step 3: Apply back transformation (CUNMTR) */
    if (jobz == 'V' || jobz == 'v') {
        status = cunmtr_ref('L', uplo, 'N', n, n, a, lda, tau, a, lda, tau_work, lwork - n, &iwork);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    return 0;
}


