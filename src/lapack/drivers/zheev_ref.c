#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations for referenced functions */
FBR_EXPORT int zhetrd_ref(char uplo, int n, double _Complex *a, int lda, double *d, double *e, double _Complex *tau, double _Complex *work, int lwork, int *info);
FBR_EXPORT int dteqr_ref(char compz, int n, double *d, double *e, double *z, int ldz, double *work, int *info);
FBR_EXPORT int zunmtr_ref(char side, char uplo, char trans, int m, int n, double _Complex *a, int lda, const double _Complex *tau,
               double _Complex *c, int ldc, double _Complex *work, int lwork, int *info);

/* ZHEEV - Driver routine for Hermitian eigenvalue decomposition (complex double precision) */
FBR_EXPORT int zheev_ref(char jobz, char uplo, int n, double _Complex *a, int lda, double *w, double _Complex *work, int lwork, int *info)
{
    int i, j, k;
    double *e = NULL;
    double _Complex *tau = NULL;
    double _Complex *z = NULL;
    double _Complex *tau_work = NULL;
    double *work_r = NULL;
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
    e = (double *)(work + 2*n);
    
    tau = work;
    if (jobz == 'V' || jobz == 'v') {
        z = a;
        tau_work = work + n;
    } else {
        tau_work = work + n;
    }

    /* Step 1: Reduce to tridiagonal (ZHETRD) */
    status = zhetrd_ref(uplo, n, a, lda, w, e, tau, tau_work, lwork - n, &iwork);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 2: Solve tridiagonal problem (DTEQR) */
    /* Convert complex eigenvector matrix to double for DTEQR */
    if (jobz == 'V' || jobz == 'v') {
        double *z_double = (double *)a;
        double *z_work = (double *)(tau_work);
        
        status = dteqr_ref('V', n, w, e, z_double, lda, z_work, &iwork);
    } else {
        double *z_work = (double *)(tau_work);
        status = dteqr_ref('N', n, w, e, (double *)a, lda, z_work, &iwork);
    }
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 3: Apply back transformation (ZUNMTR) */
    if (jobz == 'V' || jobz == 'v') {
        status = zunmtr_ref('L', uplo, 'N', n, n, a, lda, tau, a, lda, tau_work, lwork - n, &iwork);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    return 0;
}


