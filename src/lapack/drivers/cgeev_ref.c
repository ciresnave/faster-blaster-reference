#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
FBR_EXPORT int cgehrd_ref(int n, int ilo, int ihi, float _Complex *a, int lda, float _Complex *tau, float _Complex *work, int lwork, int *info);
FBR_EXPORT int chseqr_ref(char job, char compz, int n, int ilo, int ihi, float _Complex *h, int ldh, float _Complex *w,
               float _Complex *z, int ldz, float _Complex *work, int lwork, int *info);
FBR_EXPORT int ctrevc_ref(char side, char howmny, int *select, int n, float _Complex *t, int ldt, float _Complex *vl, int ldvl,
               float _Complex *vr, int ldvr, int mm, int *m, float _Complex *work, float *rwork, int *info);

/* CGEEV - General eigenvalue decomposition (complex single precision) */
FBR_EXPORT int cgeev_ref(char jobvl, char jobvr, int n, float _Complex *a, int lda, float _Complex *w, float _Complex *vl, int ldvl,
              float _Complex *vr, int ldvr, float _Complex *work, int lwork, float *rwork, int *info)
{
    int i, j, k;
    float _Complex *tau = NULL;
    float _Complex *h_work = NULL;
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
    status = cgehrd_ref(n, ilo, ihi, a, lda, tau, h_work, lwork - n, &iwork);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 2: Compute eigenvalues and eigenvectors using HSEQR */
    if (jobvr == 'V' || jobvr == 'v') {
        status = chseqr_ref('E', 'V', n, ilo, ihi, a, lda, w, vr, ldvr, h_work, lwork - n, &iwork);
    } else {
        status = chseqr_ref('E', 'N', n, ilo, ihi, a, lda, w, vr, ldvr, h_work, lwork - n, &iwork);
    }
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Step 3: Compute left eigenvectors if requested */
    if (jobvl == 'V' || jobvl == 'v') {
        /* Compute left eigenvectors from eigenvector matrix of H^H */
        int *select = NULL;
        status = ctrevc_ref('L', 'A', select, n, a, lda, vl, ldvl, vr, ldvr, n, &k, h_work, rwork, &iwork);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    return 0;
}


