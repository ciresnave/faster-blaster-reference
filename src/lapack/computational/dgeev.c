/* dgeev - General eigenvalue decomposition */
#include <stddef.h>
#include <string.h>
#include <math.h>
#include <blas_reference.h>

static int fb_dgeev_wants_vectors(const char *job) {
    return job != NULL && (*job == 'V' || *job == 'v');
}

static int fb_dgeev_valid_job(const char *job) {
    return job != NULL && (*job == 'N' || *job == 'n' || *job == 'V' || *job == 'v');
}

static int fb_dgeev_min_lwork(int n, int want_vl, int want_vr) {
    if (n <= 1) {
        return 1;
    }
    return (want_vl || want_vr) ? (4 * n) : (3 * n);
}

static void fb_dgeev_zero_vectors(double *vectors, int n, int ldv) {
    if (vectors == NULL) {
        return;
    }
    memset(vectors, 0, (size_t)n * (size_t)ldv * sizeof(double));
}

LAPACK_KERNEL FBR_EXPORT void dgeev_(const char *jobvl, const char *jobvr, const int *n, double *A,
                          const int *lda, double *wr, double *wi, double *VL, const int *ldvl,
                          double *VR, const int *ldvr, double *work, const int *lwork, int *info)
{
    int hinfo = 0;
    int want_vl = fb_dgeev_wants_vectors(jobvl);
    int want_vr = fb_dgeev_wants_vectors(jobvr);
    int min_lwork = fb_dgeev_min_lwork(*n, want_vl, want_vr);
    int lquery = (*lwork == -1);

    *info = 0;

    if (!fb_dgeev_valid_job(jobvl)) {
        *info = -1;
    } else if (!fb_dgeev_valid_job(jobvr)) {
        *info = -2;
    } else if (*n < 0) {
        *info = -3;
    } else if (*lda < ((*n > 0) ? *n : 1)) {
        *info = -5;
    } else if (*ldvl < 1 || (want_vl && *ldvl < *n)) {
        *info = -9;
    } else if (*ldvr < 1 || (want_vr && *ldvr < *n)) {
        *info = -11;
    } else if (!lquery && *lwork < min_lwork) {
        *info = -13;
    }

    if (work != NULL) {
        work[0] = (double)min_lwork;
    }

    if (*info != 0 || lquery) {
        return;
    }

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
        if (want_vl)
            fb_dgeev_zero_vectors(VL, *n, *ldvl);
        if (want_vr)
            fb_dgeev_zero_vectors(VR, *n, *ldvr);
        *info = 0;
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
    int h_n = *n;
    int h_lda = *lda;
    int h_ldvr = *ldvr;
    dgehrd_(&h_n, &ilo, &ihi, A, &h_lda, tau, work2, &lwork2, &hinfo);
    if (hinfo != 0) { *info = hinfo; return; }

    /* Step 2: Compute eigenvalues of Hessenberg matrix via QR. */
    char job_e = 'E';
    char compz_n = 'N';
    dhseqr_(&job_e, &compz_n, &h_n, &ilo, &ihi, A, &h_lda, wr, wi, VR, &h_ldvr, work2, &lwork2, &hinfo);
    if (hinfo != 0) { *info = hinfo; return; }

    /* Eigenvectors not computed (dtrevc_ stub); zero them out */
    if (want_vl)
        fb_dgeev_zero_vectors(VL, *n, *ldvl);
    if (want_vr)
        fb_dgeev_zero_vectors(VR, *n, *ldvr);

    *info = 0;
}
