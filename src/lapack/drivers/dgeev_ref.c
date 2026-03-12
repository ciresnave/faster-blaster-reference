#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
FBR_EXPORT int dgehrd_ref(int n, int ilo, int ihi, double *a, int lda, double *tau, double *work, int lwork, int *info);
FBR_EXPORT int dhseqr_ref(char job, char compz, int n, int ilo, int ihi, double *h, int ldh, double *wr, double *wi,
               double *z, int ldz, double *work, int lwork, int *info);
FBR_EXPORT int dtrevc_ref(char side, char howmny, int *select, int n, double *t, int ldt, double *vl, int ldvl,
               double *vr, int ldvr, int mm, int *m, double *work, int *info);

/* DGEEV - General eigenvalue decomposition (double precision) */
FBR_EXPORT int dgeev_ref(char jobvl, char jobvr, int n, double *a, int lda, double *wr, double *wi, double *vl, int ldvl,
              double *vr, int ldvr, double *work, int lwork, int *info)
{
    int i, j, k;
    double *tau = NULL;
    double *h_work = NULL;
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
    status = dgehrd_ref(n, ilo, ihi, a, lda, tau, h_work, lwork - n, &iwork);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 2: Compute eigenvalues and eigenvectors using HSEQR */
    if (jobvr == 'V' || jobvr == 'v') {
        status = dhseqr_ref('E', 'V', n, ilo, ihi, a, lda, wr, wi, vr, ldvr, h_work, lwork - n, &iwork);
    } else {
        status = dhseqr_ref('E', 'N', n, ilo, ihi, a, lda, wr, wi, vr, ldvr, h_work, lwork - n, &iwork);
    }
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 3: Compute left eigenvectors if requested */
    if (jobvl == 'V' || jobvl == 'v') {
        /* Compute left eigenvectors from eigenvector matrix of H^T */
        int *select = NULL;
        status = dtrevc_ref('L', 'A', select, n, a, lda, vl, ldvl, vr, ldvr, n, &k, h_work, &iwork);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    return 0;
}


