#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
FBR_EXPORT int sgehrd_ref(int n, int ilo, int ihi, float *a, int lda, float *tau, float *work, int lwork, int *info);
FBR_EXPORT int shseqr_ref(char job, char compz, int n, int ilo, int ihi, float *h, int ldh, float *wr, float *wi,
               float *z, int ldz, float *work, int lwork, int *info);
FBR_EXPORT int strevc_ref(char side, char howmny, int *select, int n, float *t, int ldt, float *vl, int ldvl,
               float *vr, int ldvr, int mm, int *m, float *work, int *info);

/* SGEEV - General eigenvalue decomposition (single precision) */
FBR_EXPORT int sgeev_ref(char jobvl, char jobvr, int n, float *a, int lda, float *wr, float *wi, float *vl, int ldvl,
              float *vr, int ldvr, float *work, int lwork, int *info)
{
    int i, j, k;
    float *tau = NULL;
    float *h_work = NULL;
    int iwork;
    int status;
    int ilo = 1;
    int ihi = n;

    *info = 0;

    /* Validate input */
    if (lwork < n) {
        *info = -11;
        return *info;
    }

    /* Allocate workspace */
    tau = work;
    h_work = work + n;

    /* Step 1: Reduce to Hessenberg form using GEHRD */
    status = sgehrd_ref(n, ilo, ihi, a, lda, tau, h_work, lwork - n, &iwork);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 2: Compute eigenvalues and eigenvectors using HSEQR */
    if (jobvr == 'V' || jobvr == 'v') {
        status = shseqr_ref('E', 'V', n, ilo, ihi, a, lda, wr, wi, vr, ldvr, h_work, lwork - n, &iwork);
    } else {
        status = shseqr_ref('E', 'N', n, ilo, ihi, a, lda, wr, wi, vr, ldvr, h_work, lwork - n, &iwork);
    }
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 3: Compute left eigenvectors if requested */
    if (jobvl == 'V' || jobvl == 'v') {
        /* Compute left eigenvectors from eigenvector matrix of H^T */
        int *select = NULL;
        status = strevc_ref('L', 'A', select, n, a, lda, vl, ldvl, vr, ldvr, n, &k, h_work, &iwork);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    return 0;
}


