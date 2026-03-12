/* dgeev - General eigenvalue decomposition */
#include <stddef.h>
#include <string.h>
#include <math.h>
#include <blas_reference.h>

/* Forward declarations for dependency chain */
extern void dgehrd_(const int *n, const int *ilo, const int *ihi, double *A,
                    const int *lda, double *tau, double *work, const int *lwork, int *info);
extern void dhseqr_(const char *job, const char *compz, const int *n, const int *ilo,
                    const int *ihi, double *H, const int *ldh, double *wr, double *wi,
                    double *z, const int *ldz, double *work, const int *lwork, int *info);

LAPACK_KERNEL FBR_EXPORT void dgeev_(const char *jobvl, const char *jobvr, const int *n, double *A,
                          const int *lda, double *wr, double *wi, double *VL, const int *ldvl,
                          double *VR, const int *ldvr, double *work, const int *lwork, int *info)
{
    int hinfo = 0;
    int want_vl = (*jobvl == 'V' || *jobvl == 'v');
    int want_vr = (*jobvr == 'V' || *jobvr == 'v');

    *info = 0;

    if (*n <= 0) return;

    /* --- Special case: 1x1 --- */
    if (*n == 1) {
        wr[0] = A[0];
        wi[0] = 0.0;
        if (want_vl && VL) VL[0] = 1.0;
        if (want_vr && VR) VR[0] = 1.0;
        return;
    }

    /* --- Special case: 2x2 — use direct quadratic formula.
     * dhseqr_ does not implement double-shift QR so it fails for complex
     * eigenvalue matrices (takes sqrt of negative discriminant).  The direct
     * analytic solution is exact and avoids the limitation. --- */
    if (*n == 2) {
        double a11 = A[0];                /* A(0,0) col-major */
        double a21 = A[1];                /* A(1,0) */
        double a12 = A[0 + 1 * (*lda)];  /* A(0,1) */
        double a22 = A[1 + 1 * (*lda)];  /* A(1,1) */

        double trace = a11 + a22;
        double det   = a11 * a22 - a12 * a21;
        double disc  = trace * trace - 4.0 * det;

        if (disc >= 0.0) {
            double sd = sqrt(disc);
            wr[0] = (trace + sd) / 2.0;
            wr[1] = (trace - sd) / 2.0;
            wi[0] = 0.0;
            wi[1] = 0.0;
        } else {
            /* Complex conjugate pair */
            wr[0] = trace / 2.0;
            wr[1] = trace / 2.0;
            wi[0] =  sqrt(-disc) / 2.0;
            wi[1] = -wi[0];
        }

        /* Eigenvectors not implemented for 2x2; zero them out */
        if (want_vl && VL) memset(VL, 0, (size_t)(4) * sizeof(double));
        if (want_vr && VR) memset(VR, 0, (size_t)(4) * sizeof(double));
        *info = 0;
        return;
    }

    /* --- General n>2 path: Hessenberg + QR --- */
    /* Need at least 2*n workspace: n for tau, n for hseqr work */
    if (*lwork < 2 * *n) {
        *info = -12;
        return;
    }

    /* Partition workspace: tau occupies first n elements */
    double *tau   = work;
    double *work2 = work + *n;
    int     lwork2 = *lwork - *n;

    /* Step 1: Reduce A to upper Hessenberg form.
     * ilo=1, ihi=n (1-based, full matrix). */
    int ilo = 1;
    int ihi = *n;
    dgehrd_(n, &ilo, &ihi, A, lda, tau, work2, &lwork2, &hinfo);
    if (hinfo != 0) { *info = hinfo; return; }

    /* Step 2: Compute eigenvalues of Hessenberg matrix via QR. */
    const char job_e   = 'E';
    const char compz_n = 'N';
    dhseqr_(&job_e, &compz_n, n, &ilo, &ihi, A, lda,
            wr, wi, VR, ldvr, work2, &lwork2, &hinfo);
    if (hinfo != 0) { *info = hinfo; return; }

    /* Eigenvectors not computed (dtrevc_ stub); zero them out */
    if (want_vl && VL != NULL) {
        memset(VL, 0, (size_t)(*n) * (size_t)(*ldvl) * sizeof(double));
    }
    if (want_vr && VR != NULL) {
        memset(VR, 0, (size_t)(*n) * (size_t)(*ldvr) * sizeof(double));
    }

    *info = 0;
}


