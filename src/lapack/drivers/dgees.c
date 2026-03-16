#include <blas_reference.h>
#include <string.h>
extern void dgehrd_(int *n, int *ilo, int *ihi, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
extern void dhseqr_(const char *job, const char *compz, const int *n, const int *ilo, const int *ihi, double *H,
                    const int *ldh, double *wr, double *wi, double *z, const int *ldz, double *work, const int *lwork,
                    int *info);

/**
 * DGEES - Compute Schur decomposition of a matrix (double precision)
 *
 * Computes the Schur decomposition (A = Z*T*Z^T) where T is in Schur form
 * and Z is orthogonal. Optionally computes eigenvalues.
 */
LAPACK_KERNEL FBR_EXPORT void dgees_(char *jobvs, char *sort, int (*select)(const double *, const double *), int *n,
                                     double *a, int *lda, int *sdim, double *wr, double *wi, double *vs, int *ldvs,
                                     double *work, int *lwork, int *bwork, int *info) {
    int i, j, iinfo;
    int lwork_gehrd, lwork_hseqr, lwork_needed;
    double *work_ptr;

    *info = 0;
    *sdim = 0;

    /* Validate inputs */
    if (*n < 0) {
        *info = -4;
        return;
    }
    if (*lda < (*n > 1 ? *n : 1)) {
        *info = -6;
        return;
    }
    if (*ldvs < (*n > 1 ? *n : 1)) {
        *info = -10;
        return;
    }

    /* Quick return */
    if (*n == 0) {
        if (*lwork == -1)
            work[0] = 1.0;
        return;
    }

    if (*n == 1) {
        if (jobvs[0] == 'V')
            vs[0] = 1.0;
        wr[0] = a[0];
        wi[0] = 0.0;
        *sdim = 1;
        if (*lwork == -1)
            work[0] = 1.0;
        return;
    }

    /* Determine workspace needed */
    lwork_gehrd = *n;
    lwork_hseqr = *n;
    lwork_needed = 2 * *n + 32 * *n; /* Approximate for both GEHRD and HSEQR */

    if (*lwork == -1) {
        work[0] = (double)lwork_needed;
        return;
    }

    if (*lwork < lwork_needed) {
        *info = -12;
        return;
    }

    /* Step 1: Reduce to Hessenberg form A = Z*H*Z^T */
    int ilo = 1, ihi = *n;
    double *tau = work;
    work_ptr = work + *n;
    int lwork_red = *lwork - *n;

    dgehrd_(n, &ilo, &ihi, a, lda, tau, work_ptr, &lwork_red, &iinfo);
    if (iinfo != 0) {
        *info = iinfo;
        return;
    }

    /* Initialize vs if needed */
    if (jobvs[0] == 'V') {
        memset(vs, 0, (size_t)(*ldvs * *n) * sizeof(double));
        for (i = 0; i < *n; i++)
            vs[i * *ldvs + i] = 1.0;
    }

    /* Step 2: Apply implicit QR iteration to upper Hessenberg matrix */
    char job_schur = 'S';
    char compvs_arg = (jobvs[0] == 'V') ? 'I' : 'N';
    lwork_red = *lwork - (int)(work_ptr - work);

    dhseqr_(&job_schur, &compvs_arg, n, &ilo, &ihi, a, lda, wr, wi, vs, ldvs, work_ptr, &lwork_red, &iinfo);
    if (iinfo != 0) {
        *info = iinfo + 1;
        return;
    }

    /* Count selected eigenvalues if sorting requested */
    if (sort[0] != 'N' && select != NULL) {
        *sdim = 0;
        for (i = 0; i < *n; i++) {
            if (select(&wr[i], &wi[i])) {
                *sdim = *sdim + 1;
                bwork[i] = 1;
            } else {
                bwork[i] = 0;
            }
        }
    } else {
        *sdim = *n;
    }
    (void)j;
}
