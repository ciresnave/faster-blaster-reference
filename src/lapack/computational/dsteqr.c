#include <blas_reference.h>
#include <float.h>
#include <math.h>

/*
 * DSTEQR — Compute eigenvalues and optionally eigenvectors of a real
 * symmetric tridiagonal matrix using the implicit QL algorithm.
 *
 * COMPZ = 'N': eigenvalues only (delegates to DSTERF)
 * COMPZ = 'V': eigenvalues + eigenvectors; Z contains accumulated Q on input
 * COMPZ = 'I': eigenvalues + eigenvectors; Z initialised to identity
 */
extern void dsterf_(const int *n, double *d, double *e, int *info);

LAPACK_KERNEL FBR_EXPORT void dsteqr_(char *compz, int *n, double *d, double *e, double *z, int *ldz, double *work,
                                      int *info) {
    (void)work;
    *info = 0;
    const int nv = *n;
    const int ldz_v = *ldz;
    const int init_z = (compz[0] == 'I' || compz[0] == 'i');

    if (compz[0] != 'N' && compz[0] != 'n' && compz[0] != 'V' && compz[0] != 'v' && compz[0] != 'I' &&
        compz[0] != 'i') {
        *info = -1;
        return;
    }
    if (nv < 0) {
        *info = -2;
        return;
    }
    if (nv == 0)
        return;

    if (compz[0] == 'N' || compz[0] == 'n') {
        dsterf_(n, d, e, info);
        return;
    }

    if (init_z) {
        for (int j = 0; j < nv; j++)
            for (int i = 0; i < nv; i++)
                z[i + (ptrdiff_t)j * ldz_v] = (i == j) ? 1.0 : 0.0;
    }
    if (nv == 1)
        return;

    /* IMTQL2 QL iteration with Wilkinson shifts */
    const double eps = DBL_EPSILON;
    const int maxiter = 30;
    for (int l = 0; l < nv; l++) {
        int iter = 0;
        int m;
        do {
            for (m = l; m < nv - 1; m++) {
                double tst = fabs(d[m]) + fabs(d[m + 1]);
                if (fabs(e[m]) <= eps * tst)
                    break;
            }
            if (m == l)
                break;
            if (iter++ == maxiter) {
                *info = l + 1;
                return;
            }

            double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            double rv = sqrt((g * g) + 1.0);
            g = d[m] - d[l] + e[l] / (g + (g >= 0.0 ? fabs(rv) : -fabs(rv)));

            double s = 1.0, c = 1.0, p = 0.0;
            for (int i = m - 1; i >= l; i--) {
                double f = s * e[i];
                double b = c * e[i];
                if (fabs(f) >= fabs(g)) {
                    c = g / f;
                    rv = sqrt((c * c) + 1.0);
                    if (i + 1 < nv)
                        e[i + 1] = f * rv;
                    s = 1.0 / rv;
                    c *= s;
                } else {
                    s = f / g;
                    rv = sqrt((s * s) + 1.0);
                    if (i + 1 < nv)
                        e[i + 1] = g * rv;
                    c = 1.0 / rv;
                    s *= c;
                }
                g = d[i + 1] - p;
                rv = ((d[i] - g) * s) + (2.0 * c * b);
                p = s * rv;
                d[i + 1] = g + p;
                g = (c * rv) - b;
                for (int k = 0; k < nv; k++) {
                    double tmp = z[k + (ptrdiff_t)(i + 1) * ldz_v];
                    z[k + (ptrdiff_t)(i + 1) * ldz_v] = (s * z[k + (ptrdiff_t)i * ldz_v]) + (c * tmp);
                    z[k + (ptrdiff_t)i * ldz_v] = (c * z[k + (ptrdiff_t)i * ldz_v]) - (s * tmp);
                }
            }
            d[l] -= p;
            e[l] = g;
            if (m < nv - 1)
                e[m] = 0.0;
        } while (1);
    }
}
