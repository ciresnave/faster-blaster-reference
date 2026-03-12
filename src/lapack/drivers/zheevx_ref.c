#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
FBR_EXPORT int zhetrd_ref(char uplo, int n, double _Complex *a, int lda, double *d, double *e, double _Complex *tau, double _Complex *work, int lwork, int *info);
FBR_EXPORT int dteqr_ref(char compz, int n, double *d, double *e, double *z, int ldz, double *work, int *info);
FBR_EXPORT int zunmtr_ref(char side, char uplo, char trans, int m, int n, double _Complex *a, int lda, const double _Complex *tau,
               double _Complex *c, int ldc, double _Complex *work, int lwork, int *info);

/* ZHEEVX - Selective hermitian eigenvalue decomposition (complex double precision) */
FBR_EXPORT int zheevx_ref(char jobz, char range, char uplo, int n, double _Complex *a, int lda, double vl, double vu, int il, int iu,
               double abstol, int *m, double *w, double _Complex *z, int ldz, double _Complex *work, int lwork, double *rwork, int *iwork, int *ifail, int *info)
{
    int i, j, k;
    double *e = NULL;
    double _Complex *tau = NULL;
    double _Complex *z_temp = NULL;
    double _Complex *tau_work = NULL;
    int iwork2;
    int status;
    int n_eigs = 0;

    *info = 0;
    *m = 0;

    /* Validate input */
    if ((jobz != 'N' && jobz != 'V') || (range != 'A' && range != 'V' && range != 'I') || 
        (uplo != 'U' && uplo != 'L')) {
        *info = -1;
        return *info;
    }

    if (lwork < n) {
        *info = -8;
        return *info;
    }

    /* Allocate workspace */
    e = (double *)(work + 2*n);
    tau = work;
    if (jobz == 'V' || jobz == 'v') {
        z_temp = a;
        tau_work = work + n;
    } else {
        z_temp = NULL;
        tau_work = work + n;
    }

    /* Step 1: Reduce to tridiagonal form using ZHETRD */
    status = zhetrd_ref(uplo, n, a, lda, w, e, tau, tau_work, lwork - n, &iwork2);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 2: Solve tridiagonal problem using DTEQR */
    if (jobz == 'V' || jobz == 'v') {
        double *z_double = (double *)a;
        double *z_work = (double *)(tau_work);
        
        status = dteqr_ref('V', n, w, e, z_double, lda, z_work, &iwork2);
    } else {
        double *z_work = (double *)(tau_work);
        status = dteqr_ref('N', n, w, e, (double *)a, lda, z_work, &iwork2);
    }
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 3: Select eigenvalues based on range */
    for (i = 0; i < n; i++) {
        int select = 0;
        if (range == 'A' || range == 'a') {
            select = 1;
        } else if (range == 'V' || range == 'v') {
            if (w[i] >= vl && w[i] <= vu) {
                select = 1;
            }
        } else if (range == 'I' || range == 'i') {
            if (i >= il - 1 && i < iu) {
                select = 1;
            }
        }
        
        if (select) {
            if (jobz == 'V' || jobz == 'v') {
                for (j = 0; j < n; j++) {
                    z[j + n_eigs * ldz] = a[j + i * lda];
                }
            }
            w[n_eigs] = w[i];
            ifail[n_eigs] = 0;
            n_eigs++;
        }
    }

    *m = n_eigs;

    /* Step 4: Back transform selected eigenvectors using ZUNMTR */
    if ((jobz == 'V' || jobz == 'v') && n_eigs > 0) {
        status = zunmtr_ref('L', uplo, 'N', n, n_eigs, a, lda, tau, z, ldz, tau_work, lwork - n, &iwork2);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    return 0;
}


