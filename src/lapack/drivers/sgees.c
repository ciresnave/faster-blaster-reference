#include <blas_reference.h>
#include <string.h>
extern void sgehrd_(const int *n, const int *ilo, const int *ihi, float *A, const int *lda, float *tau, float *work,
                    const int *lwork, int *info);
extern void shseqr_(const char *job, const char *compz, const int *n, const int *ilo, const int *ihi, float *H,
                    const int *ldh, float *wr, float *wi, float *z, const int *ldz, float *work, const int *lwork,
                    int *info);

/**
 * SGEES - Compute Schur decomposition of a matrix
 *
 * Computes the Schur decomposition (A = Z*T*Z^T) where T is in Schur form
 * and Z is orthogonal. Optionally computes eigenvalues.
 */
LAPACK_KERNEL FBR_EXPORT void sgees_(char *jobvs, char *sort, int (*select)(const float *, const float *), int *n,
                                     float *a, int *lda, int *sdim, float *wr, float *wi, float *vs, int *ldvs,
                                     float *work, int *lwork, int *bwork, int *info) {
    int i, j, iinfo;
    int lwork_needed;
    float *work_ptr;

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
    if (*ldvs < 1 || ((jobvs[0] == 'V' || jobvs[0] == 'v') && *ldvs < (*n > 1 ? *n : 1))) {
        *info = -10;
        return;
    }

    /* Quick return */
    if (*n == 0) {
        if (*lwork == -1) {
            work[0] = 1.0F;
        }
        return;
    }

    if (*n == 1) {
        if (jobvs[0] == 'V') {
            vs[0] = 1.0F;
        }
        wr[0] = a[0];
        wi[0] = 0.0F;
        if (sort[0] != 'N' && select != NULL) {
            *sdim = select(&wr[0], &wi[0]) ? 1 : 0;
            if (bwork != NULL) {
                bwork[0] = (*sdim == 1) ? 1 : 0;
            }
        } else {
            *sdim = 0;
        }
        if (*lwork == -1) {
            work[0] = 1.0F;
        }
        return;
    }

    /* Determine workspace needed */
    lwork_needed = (2 * *n) + (32 * *n); /* Approximate for both GEHRD and HSEQR */

    if (*lwork == -1) {
        work[0] = (float)lwork_needed;
        return;
    }

    if (*lwork < lwork_needed) {
        *info = -12;
        return;
    }

    /* Step 1: Reduce to Hessenberg form A = Z*H*Z^T */
    int ilo = 1;
    int ihi = *n;
    float *tau = work;
    work_ptr = work + *n;
    int lwork_red = *lwork - *n;

    sgehrd_(n, &ilo, &ihi, a, lda, tau, work_ptr, &lwork_red, &iinfo);
    if (iinfo != 0) {
        *info = iinfo;
        return;
    }

    /* Initialize vs if needed */
    if (jobvs[0] == 'V') {
        memset(vs, 0, (size_t)(*ldvs * *n) * sizeof(float));
        for (i = 0; i < *n; i++) {
            vs[(i * *ldvs) + i] = 1.0F;
        }
    }

    /* Step 2: Apply implicit QR iteration to upper Hessenberg matrix */
    char job_schur = 'S';
    char compvs_arg = (jobvs[0] == 'V') ? 'I' : 'N';
    lwork_red = *lwork - (int)(work_ptr - work);

    shseqr_(&job_schur, &compvs_arg, n, &ilo, &ihi, a, lda, wr, wi, vs, ldvs, work_ptr, &lwork_red, &iinfo);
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
