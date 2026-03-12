#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations for referenced functions */
FBR_EXPORT int dsytrd_ref(char uplo, int n, double *a, int lda, double *d, double *e, double *tau, double *work, int lwork, int *info);
FBR_EXPORT int dteqr_ref(char compz, int n, double *d, double *e, double *z, int ldz, double *work, int *info);
FBR_EXPORT int dormtr_ref(char side, char uplo, char trans, int m, int n, const double *a, int lda, const double *tau,
               double *c, int ldc, double *work, int lwork, int *info);

/* DSYEV - Driver routine for symmetric eigenvalue decomposition (double precision) */
FBR_EXPORT int dsyev_ref(char jobz, char uplo, int n, double *a, int lda, double *w, double *work, int lwork, int *info)
{
    int i, j, k;
    double *e = NULL;
    double *tau = NULL;
    double *z = NULL;
    double *tau_work = NULL;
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

    /* Step 1: Reduce to tridiagonal (DSYTRD) */
    status = dsytrd_ref(uplo, n, a, lda, w, e, tau, tau_work, lwork - 2*n, &iwork);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 2: Solve tridiagonal problem (DTEQR) */
    if (jobz == 'V' || jobz == 'v') {
        status = dteqr_ref('V', n, w, e, a, lda, tau_work, &iwork);
    } else {
        status = dteqr_ref('N', n, w, e, a, lda, tau_work, &iwork);
    }
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 3: Apply back transformation (DORMTR) */
    if (jobz == 'V' || jobz == 'v') {
        status = dormtr_ref('L', uplo, 'N', n, n, a, lda, tau, a, lda, tau_work, lwork - 2*n, &iwork);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    return 0;
}


