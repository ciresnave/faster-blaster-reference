#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
FBR_EXPORT int chetrd_ref(char uplo, int n, float _Complex *a, int lda, float *d, float *e, float _Complex *tau, float _Complex *work, int lwork, int *info);
FBR_EXPORT int steqr_ref(char compz, int n, float *d, float *e, float *z, int ldz, float *work, int *info);
FBR_EXPORT int cunmtr_ref(char side, char uplo, char trans, int m, int n, float _Complex *a, int lda, const float _Complex *tau,
               float _Complex *c, int ldc, float _Complex *work, int lwork, int *info);

/* CHEEVX - Selective hermitian eigenvalue decomposition (complex single precision) */
FBR_EXPORT int cheevx_ref(char jobz, char range, char uplo, int n, float _Complex *a, int lda, float vl, float vu, int il, int iu,
               float abstol, int *m, float *w, float _Complex *z, int ldz, float _Complex *work, int lwork, int *rwork, int *iwork, int *ifail, int *info)
{
    int i, j, k;
    float *e = NULL;
    float _Complex *tau = NULL;
    float _Complex *z_temp = NULL;
    float _Complex *tau_work = NULL;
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
    e = (float *)(work + 2*n);
    tau = work;
    if (jobz == 'V' || jobz == 'v') {
        z_temp = a;
        tau_work = work + n;
    } else {
        z_temp = NULL;
        tau_work = work + n;
    }

    /* Step 1: Reduce to tridiagonal form using CHETRD */
    status = chetrd_ref(uplo, n, a, lda, w, e, tau, tau_work, lwork - n, &iwork2);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 2: Solve tridiagonal problem using STEQR */
    if (jobz == 'V' || jobz == 'v') {
        float *z_float = (float *)a;
        float *z_work = (float *)(tau_work);
        
        status = steqr_ref('V', n, w, e, z_float, lda, z_work, &iwork2);
    } else {
        float *z_work = (float *)(tau_work);
        status = steqr_ref('N', n, w, e, (float *)a, lda, z_work, &iwork2);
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

    /* Step 4: Back transform selected eigenvectors using CUNMTR */
    if ((jobz == 'V' || jobz == 'v') && n_eigs > 0) {
        status = cunmtr_ref('L', uplo, 'N', n, n_eigs, a, lda, tau, z, ldz, tau_work, lwork - n, &iwork2);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    return 0;
}


