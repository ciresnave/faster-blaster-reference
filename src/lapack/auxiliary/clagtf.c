#include <blas_reference.h>
#include <float.h>
#include <math.h>

static float clagtf_abs(float _Complex value) {
    return hypotf(crealf(value), cimagf(value));
}

LAPACK_AUX FBR_EXPORT void clagtf_(int *n, float _Complex *a, float _Complex *lambda, float _Complex *b,
                                   float _Complex *c, float _Complex *tol, float _Complex *d, int *in, int *info) {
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
        if (clagtf_abs(a[0]) == 0.0F) {
            in[0] = 1;
        }
        return;
    }

    float tl = fmaxf(clagtf_abs(*tol), FLT_EPSILON);
    float scale1 = clagtf_abs(a[0]) + clagtf_abs(b[0]);

    for (int k = 0; k < *n - 1; ++k) {
        a[k + 1] -= *lambda;
        float scale2 = clagtf_abs(c[k]) + clagtf_abs(a[k + 1]);
        if (k < *n - 2) {
            scale2 += clagtf_abs(b[k + 1]);
        }

        float piv1 = (clagtf_abs(a[k]) == 0.0F) ? 0.0F : clagtf_abs(a[k]) / scale1;
        if (clagtf_abs(c[k]) == 0.0F) {
            in[k] = 0;
            scale1 = scale2;
            if (k < *n - 2) {
                d[k] = 0.0F + (0.0F * _Complex_I);
            }
        } else {
            float piv2 = clagtf_abs(c[k]) / scale2;
            if (piv2 <= piv1) {
                in[k] = 0;
                scale1 = scale2;
                c[k] /= a[k];
                a[k + 1] -= c[k] * b[k];
                if (k < *n - 2) {
                    d[k] = 0.0F + (0.0F * _Complex_I);
                }
            } else {
                in[k] = 1;
                float _Complex mult = a[k] / c[k];
                a[k] = c[k];
                float _Complex temp = a[k + 1];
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

    if (clagtf_abs(a[*n - 1]) <= scale1 * tl && in[*n - 1] == 0) {
        in[*n - 1] = *n;
    }
}
