#include <blas_reference.h>
#include <float.h>
#include <math.h>

/*
 * DSTEV — Compute eigenvalues (and optionally eigenvectors) of a real
 * symmetric tridiagonal matrix T.
 *
 * Uses the IMTQL2 QL algorithm (Wilkinson shifts) for the combined
 * eigenvalue+eigenvector case; DSTERF is called for eigenvalues only.
 *
 * JOBZ  (in)  'N' = eigenvalues only, 'V' = also eigenvectors
 * N     (in)  Order of the matrix
 * D     (i/o) Diagonal; overwritten with eigenvalues on exit
 * E     (i/o) Sub-diagonal (n-1 elements); destroyed on exit
 * Z     (out) If JOBZ='V', n×n eigenvector matrix (column-major, ldz rows)
 * LDZ   (in)  Leading dimension of Z (>= n when JOBZ='V')
 * WORK  (in)  Workspace; not used when JOBZ='N' (reserved for compatibility)
 * INFO  (out) 0 = success, >0 = index of eigenvalue that failed to converge
 */
extern void dsterf_(const int *n, double *d, double *e, int *info);

LAPACK_KERNEL FBR_EXPORT void dstev_(const char *jobz, const int *n, double *d, double *e, double *z, const int *ldz,
                                     double *work, int *info) {
    (void)work;
    *info = 0;
    const int nv = *n;
    const int ldz_v = *ldz;
    const int want_z = (jobz[0] == 'V' || jobz[0] == 'v');

    if (jobz[0] != 'N' && jobz[0] != 'n' && !want_z) {
        *info = -1;
        return;
    }
    if (nv < 0) {
        *info = -2;
        return;
    }
    if (want_z && ldz_v < (nv > 1 ? nv : 1)) {
        *info = -6;
        return;
    }
    if (nv == 0)
        return;

    if (!want_z) {
        /* Eigenvalues only — delegate to DSTERF */
        dsterf_(n, d, e, info);
        return;
    }

    /* --- Eigenvalues + eigenvectors: IMTQL2 QL algorithm (EISPACK) --- */
    /* Initialise Z = I_n */
    for (int j = 0; j < nv; j++) {
        for (int i = 0; i < nv; i++)
            z[i + (long)j * ldz_v] = (i == j) ? 1.0 : 0.0;
    }

    if (nv == 1)
        return;

    /* Copy sub-diagonal so e[nv-1] = 0 (QL needs an extra zero sentinel) */
    /* e already has nv-1 meaningful entries; we just need e[nv-1]=0 which
       LAPACK callers guarantee OR we treat the array as 0-extended.        */
    const double eps = DBL_EPSILON;
    const int maxiter = 30;

    for (int l = 0; l < nv; l++) {
        int iter = 0;
        int m;
        do {
            /* Find the smallest sub-diagonal element e[m-1] that's negligible */
            for (m = l; m < nv - 1; m++) {
                double tst = fabs(d[m]) + fabs(d[m + 1]);
                if (fabs(e[m]) <= eps * tst)
                    break;
            }
            if (m == l)
                break; /* d[l] has converged */
            if (iter++ == maxiter) {
                *info = l + 1;
                return;
            }

            /* Compute Wilkinson shift from trailing 2×2 */
            double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            double r = sqrt(g * g + 1.0);
            g = d[m] - d[l] + e[l] / (g + (g >= 0.0 ? fabs(r) : -fabs(r)));

            double s = 1.0, c = 1.0, p = 0.0;
            for (int i = m - 1; i >= l; i--) {
                double f = s * e[i];
                double b = c * e[i];
                if (fabs(f) >= fabs(g)) {
                    c = g / f;
                    r = sqrt(c * c + 1.0);
                    if (i + 1 < nv)
                        e[i + 1] = f * r; /* write to e[i+1] */
                    s = 1.0 / r;
                    c *= s;
                } else {
                    s = f / g;
                    r = sqrt(s * s + 1.0);
                    if (i + 1 < nv)
                        e[i + 1] = g * r;
                    c = 1.0 / r;
                    s *= c;
                }
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
                /* Apply rotation to columns i and i+1 of Z */
                for (int k = 0; k < nv; k++) {
                    double tmp = z[k + (long)(i + 1) * ldz_v];
                    z[k + (long)(i + 1) * ldz_v] = s * z[k + (long)i * ldz_v] + c * tmp;
                    z[k + (long)i * ldz_v] = c * z[k + (long)i * ldz_v] - s * tmp;
                }
            }
            d[l] -= p;
            e[l] = g;
            if (m < nv - 1)
                e[m] = 0.0;
        } while (1);
    }
}
