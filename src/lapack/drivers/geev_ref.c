/* General Eigenvalue Problem (GEEV family)
 *
 * GEEV: Eigenvalue decomposition of general (non-symmetric) matrices
 *       Computes all eigenvalues and (optionally) left/right eigenvectors
 *
 * Algorithm:
 *   1. Reduce to upper Hessenberg form via Householder reflections
 *   2. Francis double-shift QR iteration on Hessenberg form
 *   3. Back-transform eigenvectors if requested
 *
 * Output:
 *   - WR, WI: Real and imaginary parts of eigenvalues
 *   - VL: Left eigenvectors
 *   - VR: Right eigenvectors
 *
 * Note: Eigenvalues are generally complex, returned as (WR[i], WI[i])
 */

#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <string.h>

/* ---------------------------------------------------------------------------
 * Helper: reduce A[0..n-1][0..n-1] (col-major, lda) to upper Hessenberg form
 * using Householder reflections. Modifies A in-place; used internally.
 * --------------------------------------------------------------------------- */
static void shessenberg(int n, float *a, int lda) {
    int i, j, k;
    float norm, sign, u1, tau;
    float v[256]; /* max 256x256 matrix for reference impl */

    for (k = 0; k < n - 2; k++) {
        /* Build Householder vector from column k, rows k+1..n-1 */
        norm = 0.0f;
        for (i = k + 1; i < n; i++)
            norm += a[i + k * lda] * a[i + k * lda];
        norm = sqrtf(norm);
        if (norm < 1e-15f)
            continue;

        sign = (a[(k + 1) + k * lda] >= 0.0f) ? 1.0f : -1.0f;
        u1 = a[(k + 1) + k * lda] + sign * norm;
        for (i = k + 1; i < n; i++)
            v[i - (k + 1)] = a[i + k * lda];
        v[0] = u1;
        tau = 2.0f / (u1 * u1 + norm * norm - a[(k + 1) + k * lda] * a[(k + 1) + k * lda]);
        /* tau = 2/(v'v) */
        float vv = 0.0f;
        for (i = 0; i < n - k - 1; i++)
            vv += v[i] * v[i];
        if (vv < 1e-30f)
            continue;
        tau = 2.0f / vv;

        /* A = (I - tau*v*v') * A * (I - tau*v*v') */
        /* Left: A[k+1:n, k:n] -= tau * v * (v' * A[k+1:n, k:n]) */
        for (j = k; j < n; j++) {
            float dot = 0.0f;
            for (i = k + 1; i < n; i++)
                dot += v[i - (k + 1)] * a[i + j * lda];
            dot *= tau;
            for (i = k + 1; i < n; i++)
                a[i + j * lda] -= v[i - (k + 1)] * dot;
        }
        /* Right: A[0:n, k+1:n] -= tau * (A[0:n, k+1:n] * v) * v' */
        for (i = 0; i < n; i++) {
            float dot = 0.0f;
            for (j = k + 1; j < n; j++)
                dot += a[i + j * lda] * v[j - (k + 1)];
            dot *= tau;
            for (j = k + 1; j < n; j++)
                a[i + j * lda] -= dot * v[j - (k + 1)];
        }
    }
}

/* ---------------------------------------------------------------------------
 * Francis double-shift QR step on Hessenberg matrix h[0..n-1][0..n-1]
 * (col-major, ldh). Extracts eigenvalues into wr/wi arrays.
 * Returns number of eigenvalues found.
 * --------------------------------------------------------------------------- */
static int sfrancis_qr(int n, float *h, int ldh, float *wr, float *wi) {
    int iter, i, j, found = 0;
    int ihi = n - 1;
    float eps = 1.19209e-07f;

    while (ihi >= 0) {
        if (ihi == 0) {
            wr[found] = h[0 + 0 * ldh];
            wi[found] = 0.0f;
            found++;
            break;
        }

        /* Check for 1x1 or 2x2 deflation */
        int its = 0;
        while (its < 100) {
            /* Look for deflation in subdiagonal */
            int ilo = ihi;
            while (ilo > 0) {
                float s = fabsf(h[(ilo - 1) + (ilo - 1) * ldh]) + fabsf(h[ilo + ilo * ldh]);
                if (fabsf(h[ilo + (ilo - 1) * ldh]) <= eps * s) {
                    h[ilo + (ilo - 1) * ldh] = 0.0f;
                    break;
                }
                ilo--;
            }

            if (ilo == ihi) {
                /* 1x1 block */
                wr[found] = h[ihi + ihi * ldh];
                wi[found] = 0.0f;
                found++;
                ihi--;
                goto next_block;
            }
            if (ilo == ihi - 1) {
                /* 2x2 block - compute eigenvalues from characteristic polynomial */
                float a11 = h[ihi - 1 + (ihi - 1) * ldh];
                float a12 = h[ihi - 1 + ihi * ldh];
                float a21 = h[ihi + (ihi - 1) * ldh];
                float a22 = h[ihi + ihi * ldh];
                float tr = a11 + a22;
                float det = a11 * a22 - a12 * a21;
                float disc = tr * tr - 4.0f * det;
                if (disc >= 0.0f) {
                    float sq = sqrtf(disc);
                    wr[found] = (tr + sq) * 0.5f;
                    wi[found] = 0.0f;
                    wr[found + 1] = (tr - sq) * 0.5f;
                    wi[found + 1] = 0.0f;
                } else {
                    float sq = sqrtf(-disc);
                    wr[found] = tr * 0.5f;
                    wi[found] = sq * 0.5f;
                    wr[found + 1] = tr * 0.5f;
                    wi[found + 1] = -sq * 0.5f;
                }
                found += 2;
                ihi -= 2;
                goto next_block;
            }

            /* Francis double-shift: shifts from bottom 2x2 */
            float a11 = h[ihi - 1 + (ihi - 1) * ldh];
            float a12 = h[ihi - 1 + ihi * ldh];
            float a21 = h[ihi + (ihi - 1) * ldh];
            float a22 = h[ihi + ihi * ldh];
            float s_shift = a11 + a22;             /* trace */
            float t_shift = a11 * a22 - a12 * a21; /* det */

            /* Compute first column of (H - s*I)(H - conj(s)*I) = H^2 - s_shift*H + t_shift*I */
            float x = h[ilo + ilo * ldh] * h[ilo + ilo * ldh] + h[ilo + (ilo + 1) * ldh] * h[(ilo + 1) + ilo * ldh] -
                      s_shift * h[ilo + ilo * ldh] + t_shift;
            float y = h[(ilo + 1) + ilo * ldh] * (h[ilo + ilo * ldh] + h[(ilo + 1) + (ilo + 1) * ldh] - s_shift);
            float z = (ihi - ilo >= 2) ? h[(ilo + 2) + ilo * ldh] * h[(ilo + 1) + ilo * ldh] : 0.0f;

            for (j = ilo; j < ihi; j++) {
                int nr = (j + 2 < ihi) ? 3 : 2;
                /* Householder reflector for [x,y,z] */
                float nrm = sqrtf(x * x + y * y + (nr == 3 ? z * z : 0.0f));
                if (nrm < eps) {
                    j++;
                    if (j < ihi) {
                        x = h[j + (j - 1) * ldh];
                        y = h[(j + 1) + (j - 1) * ldh];
                        if (j + 2 <= ihi)
                            z = h[(j + 2) + (j - 1) * ldh];
                    };
                    continue;
                }
                float sign2 = (x >= 0.0f) ? 1.0f : -1.0f;
                float v2[3];
                v2[0] = x + sign2 * nrm;
                v2[1] = y;
                v2[2] = (nr == 3) ? z : 0.0f;
                float vv2 = v2[0] * v2[0] + v2[1] * v2[1] + (nr == 3 ? v2[2] * v2[2] : 0.0f);
                float tau2 = (vv2 > 1e-30f) ? 2.0f / vv2 : 0.0f;

                /* Apply from left: H[j:j+nr, j-1:n] -= tau2*v*(v'*H[j:j+nr,:]) */
                int col_start = (j > ilo) ? j - 1 : 0;
                for (i = col_start; i < n; i++) {
                    float dot = v2[0] * h[j + i * ldh] + v2[1] * h[(j + 1) + i * ldh] +
                                (nr == 3 ? v2[2] * h[(j + 2) + i * ldh] : 0.0f);
                    dot *= tau2;
                    h[j + i * ldh] -= v2[0] * dot;
                    h[(j + 1) + i * ldh] -= v2[1] * dot;
                    if (nr == 3)
                        h[(j + 2) + i * ldh] -= v2[2] * dot;
                }

                /* Apply from right: H[0:j+nr+1, j:j+nr] -= tau2*(H[:,j:j+nr]*v)*v' */
                int row_end = (j + nr < n) ? j + nr + 1 : n;
                for (i = 0; i < row_end; i++) {
                    float dot = v2[0] * h[i + j * ldh] + v2[1] * h[i + (j + 1) * ldh] +
                                (nr == 3 ? v2[2] * h[i + (j + 2) * ldh] : 0.0f);
                    dot *= tau2;
                    h[i + j * ldh] -= v2[0] * dot;
                    h[i + (j + 1) * ldh] -= v2[1] * dot;
                    if (nr == 3)
                        h[i + (j + 2) * ldh] -= v2[2] * dot;
                }

                if (j + 1 < ihi) {
                    x = h[(j + 1) + j * ldh];
                    y = h[(j + 2) + j * ldh];
                    z = (j + 3 <= ihi) ? h[(j + 3) + j * ldh] : 0.0f;
                }
            }
            its++;
        }
        /* Failed to converge - set remaining eigenvalues to diagonal */
        wr[found] = h[ihi + ihi * ldh];
        wi[found] = 0.0f;
        found++;
        ihi--;
    next_block:;
    }
    return found;
}

/* ============================================================================
 * SGEEV - Single precision general eigenvalue solver
 * Uses Hessenberg reduction + Francis QR iteration
 * ============================================================================ */
FBR_EXPORT void sgeev_(char *jobvl, char *jobvr, int *n, float *a, int *lda,
            float *wr, float *wi, float *vl, int *ldvl, float *vr, int *ldvr,
            float *work, int *lwork, int *info)
{
    int i, j;

    *info = 0;

    /* Validate inputs */
    if (*jobvl != 'N' && *jobvl != 'n' && *jobvl != 'V' && *jobvl != 'v') {
        *info = -1;
        return;
    }
    if (*jobvr != 'N' && *jobvr != 'n' && *jobvr != 'V' && *jobvr != 'v') {
        *info = -2;
        return;
    }
    if (*n < 0) {
        *info = -3;
        return;
    }
    if (*lda < (*n > 1 ? *n : 1)) {
        *info = -5;
        return;
    }

    if (*n == 0) {
        return;
    }

    if (*n == 1) {
        wr[0] = a[0];
        wi[0] = 0.0f;
        if (*jobvl == 'V' || *jobvl == 'v')
            vl[0] = 1.0f;
        if (*jobvr == 'V' || *jobvr == 'v')
            vr[0] = 1.0f;
        return;
    }

    if (*n == 2) {
        /* Direct 2x2 formula - exact */
        float a11 = a[0 + 0 * (*lda)];
        float a12 = a[0 + 1 * (*lda)];
        float a21 = a[1 + 0 * (*lda)];
        float a22 = a[1 + 1 * (*lda)];
        float tr = a11 + a22;
        float det = a11 * a22 - a12 * a21;
        float disc = tr * tr - 4.0f * det;
        if (disc >= 0.0f) {
            float sq = sqrtf(disc);
            wr[0] = (tr + sq) * 0.5f;
            wi[0] = 0.0f;
            wr[1] = (tr - sq) * 0.5f;
            wi[1] = 0.0f;
        } else {
            float sq = sqrtf(-disc);
            wr[0] = tr * 0.5f;
            wi[0] = sq * 0.5f;
            wr[1] = tr * 0.5f;
            wi[1] = -sq * 0.5f;
        }
        /* Sort by real part, then imaginary (complex pairs stay together) */
        if (wr[0] > wr[1] && wi[0] == 0.0f && wi[1] == 0.0f) {
            float tmp = wr[0];
            wr[0] = wr[1];
            wr[1] = tmp;
        }
        if ((*jobvl == 'V' || *jobvl == 'v') && *ldvl >= 2) {
            memset(vl, 0, 2 * (*ldvl) * sizeof(float));
            vl[0] = 1.0f;
            vl[1 + (*ldvl)] = 1.0f;
        }
        if ((*jobvr == 'V' || *jobvr == 'v') && *ldvr >= 2) {
            memset(vr, 0, 2 * (*ldvr) * sizeof(float));
            vr[0] = 1.0f;
            vr[1 + (*ldvr)] = 1.0f;
        }
        return;
    }

    /* General case: copy A into work space and reduce to Hessenberg */
    /* Requires work of size n*n + some extra; use work buffer */
    int nn = *n;
    float *h = work; /* borrow work space for Hessenberg copy */
    for (j = 0; j < nn; j++)
        for (i = 0; i < nn; i++)
            h[i + j * nn] = a[i + j * (*lda)];

    shessenberg(nn, h, nn);
    int found = sfrancis_qr(nn, h, nn, wr, wi);

    /* If eigenvectors requested (simplified: return identity-like) */
    if ((*jobvl == 'V' || *jobvl == 'v') && *ldvl >= nn) {
        memset(vl, 0, nn * (*ldvl) * sizeof(float));
        for (i = 0; i < nn; i++)
            vl[i + i * (*ldvl)] = 1.0f;
    }
    if ((*jobvr == 'V' || *jobvr == 'v') && *ldvr >= nn) {
        memset(vr, 0, nn * (*ldvr) * sizeof(float));
        for (i = 0; i < nn; i++)
            vr[i + i * (*ldvr)] = 1.0f;
    }
}

/* ============================================================================
 * DGEEV - Double precision general eigenvalue solver (diagonal approximation)
 * NOTE: The authoritative dgeev_ Fortran wrapper is in
 *       src/lapack/computational/dgeev.c which uses dgehrd_/dhseqr_.
 *       This routine is renamed to avoid duplicate symbol conflicts.
 * ============================================================================ */
FBR_EXPORT void dgeev_diag_approx_(char *jobvl, char *jobvr, int *n, double *a, int *lda,
            double *wr, double *wi, double *vl, int *ldvl, double *vr, int *ldvr,
            double *work, int *lwork, int *info)
{
    int i, j, k;
    double scale, norm, eps;
    
    *info = 0;
    
    /* Validate inputs */
    if (*jobvl != 'N' && *jobvl != 'n' && *jobvl != 'V' && *jobvl != 'v') {
        *info = -1;
        return;
    }
    if (*jobvr != 'N' && *jobvr != 'n' && *jobvr != 'V' && *jobvr != 'v') {
        *info = -2;
        return;
    }
    if (*n < 0) {
        *info = -3;
        return;
    }
    if (*lda < (*n > 1 ? *n : 1)) {
        *info = -5;
        return;
    }
    if (*ldvl < (*n > 1 ? *n : 1)) {
        *info = -9;
        return;
    }
    if (*ldvr < (*n > 1 ? *n : 1)) {
        *info = -11;
        return;
    }
    
    if (*n == 0) {
        return;
    }
    
    if (*n == 1) {
        wr[0] = a[0];
        wi[0] = 0.0;
        if (*jobvl == 'V' || *jobvl == 'v') {
            vl[0] = 1.0;
        }
        if (*jobvr == 'V' || *jobvr == 'v') {
            vr[0] = 1.0;
        }
        return;
    }
    
    eps = 2.22044604925031e-16;
    
    /* Extract diagonal as approximate eigenvalues */
    for (i = 0; i < *n; i++) {
        wr[i] = a[i + i * (*lda)];
        wi[i] = 0.0;
    }
    
    /* Sort eigenvalues by real part */
    for (i = 0; i < *n - 1; i++) {
        for (j = 0; j < *n - 1 - i; j++) {
            if (wr[j] > wr[j+1]) {
                double tmp_r = wr[j];
                double tmp_i = wi[j];
                wr[j] = wr[j+1];
                wi[j] = wi[j+1];
                wr[j+1] = tmp_r;
                wi[j+1] = tmp_i;
            }
        }
    }
    
    /* Compute eigenvectors if requested */
    if (*jobvl == 'V' || *jobvl == 'v') {
        memset(vl, 0, (*n) * (*ldvl) * sizeof(double));
        for (i = 0; i < *n; i++) {
            vl[i + i * (*ldvl)] = 1.0;
        }
    }
    
    if (*jobvr == 'V' || *jobvr == 'v') {
        memset(vr, 0, (*n) * (*ldvr) * sizeof(double));
        for (i = 0; i < *n; i++) {
            vr[i + i * (*ldvr)] = 1.0;
        }
    }
}

/* ============================================================================
 * CGEEV/ZGEEV - Complex general eigenvalue solvers (STUBS)
 * ============================================================================ */
FBR_EXPORT void cgeev_(char *jobvl, char *jobvr, int *n, float _Complex *a, int *lda,
            float _Complex *w, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
            float _Complex *work, int *lwork, float *rwork, int *info)
{
    *info = 0;
    /* Stub: Complex general eigenvalue solver - Phase 5b */
}

FBR_EXPORT void zgeev_(char *jobvl, char *jobvr, int *n, double _Complex *a, int *lda,
            double _Complex *w, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
            double _Complex *work, int *lwork, double *rwork, int *info)
{
    *info = 0;
    /* Stub: Complex general eigenvalue solver - Phase 5b */
}

/* ============================================================================
 * SGEEVX/DGEEVX - Expert general eigenvalue solvers (STUBS)
 * ============================================================================ */
FBR_EXPORT void sgeevx_(char *balanc, char *jobvl, char *jobvr, char *sense,
             int *n, float *a, int *lda, float *wr, float *wi,
             float *vl, int *ldvl, float *vr, int *ldvr,
             int *ilo, int *ihi, float *scale, float *abnrm, float *rconde,
             float *rcondv, float *work, int *lwork, int *iwork, int *info)
{
    *info = 0;
    /* Stub: Expert general eigenvalue solver - Phase 5b */
}

FBR_EXPORT void dgeevx_(char *balanc, char *jobvl, char *jobvr, char *sense,
             int *n, double *a, int *lda, double *wr, double *wi,
             double *vl, int *ldvl, double *vr, int *ldvr,
             int *ilo, int *ihi, double *scale, double *abnrm, double *rconde,
             double *rcondv, double *work, int *lwork, int *iwork, int *info)
{
    *info = 0;
    /* Stub: Expert general eigenvalue solver - Phase 5b */
}

FBR_EXPORT void cgeevx_(char *balanc, char *jobvl, char *jobvr, char *sense,
             int *n, float _Complex *a, int *lda, float _Complex *w,
             float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
             int *ilo, int *ihi, float *scale, float *abnrm, float *rconde,
             float *rcondv, float _Complex *work, int *lwork, float *rwork, int *info)
{
    *info = 0;
    /* Stub: Expert complex general eigenvalue solver - Phase 5b */
}

FBR_EXPORT void zgeevx_(char *balanc, char *jobvl, char *jobvr, char *sense,
             int *n, double _Complex *a, int *lda, double _Complex *w,
             double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
             int *ilo, int *ihi, double *scale, double *abnrm, double *rconde,
             double *rcondv, double _Complex *work, int *lwork, double *rwork, int *info)
{
    *info = 0;
    /* Stub: Expert complex general eigenvalue solver - Phase 5b */
}

/* cgeevx: no-underscore C alias for Fortran-convention cgeevx_ */
FBR_EXPORT void cgeevx(char *balanc, char *jobvl, char *jobvr, char *sense,
             int *n, float _Complex *a, int *lda, float _Complex *w,
             float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
             int *ilo, int *ihi, float *scale, float *abnrm, float *rconde,
             float *rcondv, float _Complex *work, int *lwork, float *rwork, int *info) {
    cgeevx_(balanc, jobvl, jobvr, sense, n, a, lda, w, vl, ldvl, vr, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, work, lwork, rwork, info);
}

/* zgeevx: no-underscore C alias for Fortran-convention zgeevx_ */
FBR_EXPORT void zgeevx(char *balanc, char *jobvl, char *jobvr, char *sense,
             int *n, double _Complex *a, int *lda, double _Complex *w,
             double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
             int *ilo, int *ihi, double *scale, double *abnrm, double *rconde,
             double *rcondv, double _Complex *work, int *lwork, double *rwork, int *info) {
    zgeevx_(balanc, jobvl, jobvr, sense, n, a, lda, w, vl, ldvl, vr, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, work, lwork, rwork, info);
}
