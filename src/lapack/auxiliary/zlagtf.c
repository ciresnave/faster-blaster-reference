#include <blas_reference.h>
#include <float.h>
#include <math.h>

static double zlagtf_abs(double _Complex value) {
    return hypot(creal(value), cimag(value));
}

LAPACK_AUX FBR_EXPORT void zlagtf_(int *n, double _Complex *a, double _Complex *lambda, double _Complex *b,
                                   double _Complex *c, double _Complex *tol, double _Complex *d, int *in, int *info) {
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
        if (zlagtf_abs(a[0]) == 0.0) {
            in[0] = 1;
        }
        return;
    }

    double tl = fmax(zlagtf_abs(*tol), DBL_EPSILON);
    double scale1 = zlagtf_abs(a[0]) + zlagtf_abs(b[0]);

    for (int k = 0; k < *n - 1; ++k) {
        a[k + 1] -= *lambda;
        double scale2 = zlagtf_abs(c[k]) + zlagtf_abs(a[k + 1]);
        if (k < *n - 2) {
            scale2 += zlagtf_abs(b[k + 1]);
        }

        double piv1 = (zlagtf_abs(a[k]) == 0.0) ? 0.0 : zlagtf_abs(a[k]) / scale1;
        if (zlagtf_abs(c[k]) == 0.0) {
            in[k] = 0;
            scale1 = scale2;
            if (k < *n - 2) {
                d[k] = 0.0 + (0.0 * _Complex_I);
            }
        } else {
            double piv2 = zlagtf_abs(c[k]) / scale2;
            if (piv2 <= piv1) {
                in[k] = 0;
                scale1 = scale2;
                c[k] /= a[k];
                a[k + 1] -= c[k] * b[k];
                if (k < *n - 2) {
                    d[k] = 0.0 + (0.0 * _Complex_I);
                }
            } else {
                in[k] = 1;
                double _Complex mult = a[k] / c[k];
                a[k] = c[k];
                double _Complex temp = a[k + 1];
                a[k + 1] = b[k] - (mult * temp);
                if (k < *n - 2) {
                    d[k] = b[k + 1];
                    b[k + 1] = -mult * d[k];
                }
                b[k] = temp;
                c[k] = mult;
            }

            if (fmax(piv1, piv2) <= tl && in[*n - 1] == 0) {
                in[*n - 1] = k + 1;
            }
        }
    }

    if (zlagtf_abs(a[*n - 1]) <= scale1 * tl && in[*n - 1] == 0) {
        in[*n - 1] = *n;
    }
}
