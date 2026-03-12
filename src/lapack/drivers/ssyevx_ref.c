#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
FBR_EXPORT int ssytrd_ref(char uplo, int n, float *a, int lda, float *d, float *e, float *tau, float *work, int lwork, int *info);
FBR_EXPORT int steqr_ref(char compz, int n, float *d, float *e, float *z, int ldz, float *work, int *info);
FBR_EXPORT int sormtr_ref(char side, char uplo, char trans, int m, int n, const float *a, int lda, const float *tau,
               float *c, int ldc, float *work, int lwork, int *info);

/* SSYEVX - Selective eigenvalue decomposition (single precision) */
FBR_EXPORT int ssyevx_ref(char jobz, char range, char uplo, int n, float *a, int lda, float vl, float vu, int il, int iu,
               float abstol, int *m, float *w, float *z, int ldz, float *work, int lwork, int *iwork, int *ifail, int *info)
{
    int i, j, k;
    float *e = NULL;
    float *tau = NULL;
    float *z_temp = NULL;
    float *tau_work = NULL;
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
        *info = -7;
        return *info;
    }

    /* Allocate workspace */
    e = work;
    tau = work + n;
    if (jobz == 'V' || jobz == 'v') {
        z_temp = a;
        tau_work = work + 2*n;
    } else {
        z_temp = NULL;
        tau_work = work + n;
    }

    /* Step 1: Reduce to tridiagonal form using SSYTRD */
    status = ssytrd_ref(uplo, n, a, lda, w, e, tau, tau_work, lwork - 2*n, &iwork2);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 2: Solve tridiagonal problem using STEQR */
    if (jobz == 'V' || jobz == 'v') {
        status = steqr_ref('V', n, w, e, a, lda, tau_work, &iwork2);
    } else {
        status = steqr_ref('N', n, w, e, a, lda, tau_work, &iwork2);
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

    /* Step 4: Back transform selected eigenvectors using SORMTR */
    if ((jobz == 'V' || jobz == 'v') && n_eigs > 0) {
        status = sormtr_ref('L', uplo, 'N', n, n_eigs, a, lda, tau, z, ldz, tau_work, lwork - 2*n, &iwork2);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    return 0;
}


