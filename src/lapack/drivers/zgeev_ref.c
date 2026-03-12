#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
FBR_EXPORT int zgehrd_ref(int n, int ilo, int ihi, double _Complex *a, int lda, double _Complex *tau, double _Complex *work, int lwork, int *info);
FBR_EXPORT int zhseqr_ref(char job, char compz, int n, int ilo, int ihi, double _Complex *h, int ldh, double _Complex *w,
               double _Complex *z, int ldz, double _Complex *work, int lwork, int *info);
FBR_EXPORT int ztrevc_ref(char side, char howmny, int *select, int n, double _Complex *t, int ldt, double _Complex *vl, int ldvl,
               double _Complex *vr, int ldvr, int mm, int *m, double _Complex *work, double *rwork, int *info);

/* ZGEEV - General eigenvalue decomposition (complex double precision) */
FBR_EXPORT int zgeev_ref(char jobvl, char jobvr, int n, double _Complex *a, int lda, double _Complex *w, double _Complex *vl, int ldvl,
              double _Complex *vr, int ldvr, double _Complex *work, int lwork, double *rwork, int *info)
{
    int i, j, k;
    double _Complex *tau = NULL;
    double _Complex *h_work = NULL;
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
    status = zgehrd_ref(n, ilo, ihi, a, lda, tau, h_work, lwork - n, &iwork);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 2: Compute eigenvalues and eigenvectors using HSEQR */
    if (jobvr == 'V' || jobvr == 'v') {
        status = zhseqr_ref('E', 'V', n, ilo, ihi, a, lda, w, vr, ldvr, h_work, lwork - n, &iwork);
    } else {
        status = zhseqr_ref('E', 'N', n, ilo, ihi, a, lda, w, vr, ldvr, h_work, lwork - n, &iwork);
    }
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 3: Compute left eigenvectors if requested */
    if (jobvl == 'V' || jobvl == 'v') {
        /* Compute left eigenvectors from eigenvector matrix of H^H */
        int *select = NULL;
        status = ztrevc_ref('L', 'A', select, n, a, lda, vl, ldvl, vr, ldvr, n, &k, h_work, rwork, &iwork);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    return 0;
}


