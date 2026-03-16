#include <blas_reference.h>
#include <float.h>
#include <math.h>

/*
 * SSTEQR — Single-precision symmetric tridiagonal QL algorithm.
 * See DSTEQR for documentation.
 */
extern void ssterf_(const int *n, float *d, float *e, int *info);

LAPACK_KERNEL FBR_EXPORT void ssteqr_(char *compz, int *n, float *d, float *e, float *z, int *ldz, float *work,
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
        ssterf_(n, d, e, info);
        return;
    }

    if (init_z) {
        for (int j = 0; j < nv; j++)
            for (int i = 0; i < nv; i++)
                z[i + (ptrdiff_t)j * ldz_v] = (i == j) ? 1.0F : 0.0F;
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

            float g = (d[l + 1] - d[l]) / (2.0F * e[l]);
            float rv = sqrtf((g * g) + 1.0F);
            g = d[m] - d[l] + e[l] / (g + (g >= 0.0F ? fabsf(rv) : -fabsf(rv)));

            float s = 1.0F, c = 1.0F, p = 0.0F;
            for (int i = m - 1; i >= l; i--) {
                float f = s * e[i];
                float b = c * e[i];
                if (fabsf(f) >= fabsf(g)) {
                    c = g / f;
                    rv = sqrtf((c * c) + 1.0F);
                    if (i + 1 < nv)
                        e[i + 1] = f * rv;
                    s = 1.0F / rv;
                    c *= s;
                } else {
                    s = f / g;
                    rv = sqrtf((s * s) + 1.0F);
                    if (i + 1 < nv)
                        e[i + 1] = g * rv;
                    c = 1.0F / rv;
                    s *= c;
                }
                g = d[i + 1] - p;
                rv = ((d[i] - g) * s) + (2.0F * c * b);
                p = s * rv;
                d[i + 1] = g + p;
                g = (c * rv) - b;
                for (int k = 0; k < nv; k++) {
                    float tmp = z[k + (ptrdiff_t)(i + 1) * ldz_v];
                    z[k + (ptrdiff_t)(i + 1) * ldz_v] = (s * z[k + (ptrdiff_t)i * ldz_v]) + (c * tmp);
                    z[k + (ptrdiff_t)i * ldz_v] = (c * z[k + (ptrdiff_t)i * ldz_v]) - (s * tmp);
                }
            }
            d[l] -= p;
            e[l] = g;
            if (m < nv - 1)
                e[m] = 0.0F;
        } while (1);
    }
}
