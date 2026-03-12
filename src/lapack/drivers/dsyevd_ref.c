#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
FBR_EXPORT int dsytrd_ref(char uplo, int n, double *a, int lda, double *d, double *e, double *tau, double *work, int lwork, int *info);
FBR_EXPORT int dteqr_ref(char compz, int n, double *d, double *e, double *z, int ldz, double *work, int *info);
FBR_EXPORT int dormtr_ref(char side, char uplo, char trans, int m, int n, const double *a, int lda, const double *tau,
               double *c, int ldc, double *work, int lwork, int *info);

/* DSYEVD - Divide and conquer symmetric eigenvalue solver (double precision) */
FBR_EXPORT int dsyevd_ref(char jobz, char uplo, int n, double *a, int lda, double *w, double *work, int lwork, int *info)
{
    int i, j, k;
    double *e = NULL;
    double *tau = NULL;
    double *z = NULL;
    double *tau_work = NULL;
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
    e = work;
    tau = work + n;
    if (jobz == 'V' || jobz == 'v') {
        z = a;
        tau_work = work + 2*n;
    } else {
        tau_work = work + n;
    }

    /* Step 1: Reduce to tridiagonal form using DSYTRD */
    status = dsytrd_ref(uplo, n, a, lda, w, e, tau, tau_work, lwork - 2*n, &iwork);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 2: Solve tridiagonal problem using divide-and-conquer QR iteration (DTEQR) */
    /* Note: DTEQR uses QR iteration; true D&C would use RRR algorithm, but DTEQR is sufficient for reference */
    if (jobz == 'V' || jobz == 'v') {
        status = dteqr_ref('V', n, w, e, a, lda, tau_work, &iwork);
    } else {
        status = dteqr_ref('N', n, w, e, a, lda, tau_work, &iwork);
    }
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 3: Back transform eigenvectors using DORMTR */
    if (jobz == 'V' || jobz == 'v') {
        status = dormtr_ref('L', uplo, 'N', n, n, a, lda, tau, a, lda, tau_work, lwork - 2*n, &iwork);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    return 0;
}


