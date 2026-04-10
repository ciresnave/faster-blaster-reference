#include <blas_reference.h>
#include <float.h>
#include <math.h>

LAPACK_AUX FBR_EXPORT void slagtf_(int *n, float *a, float *lambda, float *b, float *c, float *tol, float *d, int *in,
                                   int *info) {
    *info = 0;
    if (*n < 0) {
        *info = -1;
        return;
    }
    if (*n == 0) {
        return;
    }

    a[0] -= *lambda;
    in[*n - 1] = 0;
    if (*n == 1) {
        if (a[0] == 0.0F) {
            in[0] = 1;
        }
        return;
    }

    float tl = fmaxf(*tol, FLT_EPSILON);
    float scale1 = fabsf(a[0]) + fabsf(b[0]);

    for (int k = 0; k < *n - 1; ++k) {
        a[k + 1] -= *lambda;
        float scale2 = fabsf(c[k]) + fabsf(a[k + 1]);
        if (k < *n - 2) {
            scale2 += fabsf(b[k + 1]);
        }

        float piv1 = (a[k] == 0.0F) ? 0.0F : fabsf(a[k]) / scale1;
        if (c[k] == 0.0F) {
            in[k] = 0;
            scale1 = scale2;
            if (k < *n - 2) {
                d[k] = 0.0F;
            }
        } else {
            float piv2 = fabsf(c[k]) / scale2;
            if (piv2 <= piv1) {
                in[k] = 0;
                scale1 = scale2;
                c[k] /= a[k];
                a[k + 1] -= c[k] * b[k];
                if (k < *n - 2) {
                    d[k] = 0.0F;
                }
            } else {
                in[k] = 1;
                float mult = a[k] / c[k];
                a[k] = c[k];
                float temp = a[k + 1];
                a[k + 1] = b[k] - (mult * temp);
                if (k < *n - 2) {
                    d[k] = b[k + 1];
                    b[k + 1] = -mult * d[k];
                }
                b[k] = temp;
                c[k] = mult;
            }

            if (fmaxf(piv1, piv2) <= tl && in[*n - 1] == 0) {
                in[*n - 1] = k + 1;
            }
        }
    }

    if (fabsf(a[*n - 1]) <= scale1 * tl && in[*n - 1] == 0) {
        in[*n - 1] = *n;
    }
}
