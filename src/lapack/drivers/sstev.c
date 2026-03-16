#include <blas_reference.h>
#include <float.h>
#include <math.h>

/*
 * SSTEV — Compute eigenvalues (and optionally eigenvectors) of a real
 * symmetric tridiagonal matrix T.  Single-precision version of DSTEV.
 *
 * Uses the IMTQL2 QL algorithm (Wilkinson shifts) for the combined case;
 * SSTERF is called for eigenvalues only.
 */
extern void ssterf_(const int *n, float *d, float *e, int *info);

LAPACK_KERNEL FBR_EXPORT void sstev_(const char *jobz, const int *n, float *d, float *e, float *z, const int *ldz,
                                     float *work, int *info) {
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
        ssterf_(n, d, e, info);
        return;
    }

    /* Initialise Z = I_n */
    for (int j = 0; j < nv; j++) {
        for (int i = 0; i < nv; i++)
            z[i + (long)j * ldz_v] = (i == j) ? 1.0f : 0.0f;
    }
    if (nv == 1)
        return;

    const float eps = FLT_EPSILON;
    const int maxiter = 30;

    for (int l = 0; l < nv; l++) {
        int iter = 0;
        int m;
        do {
            for (m = l; m < nv - 1; m++) {
                float tst = fabsf(d[m]) + fabsf(d[m + 1]);
                if (fabsf(e[m]) <= eps * tst)
                    break;
            }
            if (m == l)
                break;
            if (iter++ == maxiter) {
                *info = l + 1;
                return;
            }

            float g = (d[l + 1] - d[l]) / (2.0f * e[l]);
            float r = sqrtf(g * g + 1.0f);
            g = d[m] - d[l] + e[l] / (g + (g >= 0.0f ? fabsf(r) : -fabsf(r)));

            float s = 1.0f, c = 1.0f, p = 0.0f;
            for (int i = m - 1; i >= l; i--) {
                float f = s * e[i];
                float b = c * e[i];
                if (fabsf(f) >= fabsf(g)) {
                    c = g / f;
                    r = sqrtf(c * c + 1.0f);
                    if (i + 1 < nv)
                        e[i + 1] = f * r;
                    s = 1.0f / r;
                    c *= s;
                } else {
                    s = f / g;
                    r = sqrtf(s * s + 1.0f);
                    if (i + 1 < nv)
                        e[i + 1] = g * r;
                    c = 1.0f / r;
                    s *= c;
                }
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0f * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
                for (int k = 0; k < nv; k++) {
                    float tmp = z[k + (long)(i + 1) * ldz_v];
                    z[k + (long)(i + 1) * ldz_v] = s * z[k + (long)i * ldz_v] + c * tmp;
                    z[k + (long)i * ldz_v] = c * z[k + (long)i * ldz_v] - s * tmp;
                }
            }
            d[l] -= p;
            e[l] = g;
            if (m < nv - 1)
                e[m] = 0.0f;
        } while (1);
    }
}
