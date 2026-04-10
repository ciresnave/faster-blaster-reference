#include <blas_reference.h>
#include <float.h>
#include <math.h>

LAPACK_AUX FBR_EXPORT void dlagtf_(int *n, double *a, double *lambda, double *b, double *c, double *tol, double *d,
                                   int *in, int *info) {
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
        if (a[0] == 0.0) {
            in[0] = 1;
        }
        return;
    }

    double tl = fmax(*tol, DBL_EPSILON);
    double scale1 = fabs(a[0]) + fabs(b[0]);

    for (int k = 0; k < *n - 1; ++k) {
        a[k + 1] -= *lambda;
        double scale2 = fabs(c[k]) + fabs(a[k + 1]);
        if (k < *n - 2) {
            scale2 += fabs(b[k + 1]);
        }

        double piv1 = (a[k] == 0.0) ? 0.0 : fabs(a[k]) / scale1;
        if (c[k] == 0.0) {
            in[k] = 0;
            scale1 = scale2;
            if (k < *n - 2) {
                d[k] = 0.0;
            }
        } else {
            double piv2 = fabs(c[k]) / scale2;
            if (piv2 <= piv1) {
                in[k] = 0;
                scale1 = scale2;
                c[k] /= a[k];
                a[k + 1] -= c[k] * b[k];
                if (k < *n - 2) {
                    d[k] = 0.0;
                }
            } else {
                in[k] = 1;
                double mult = a[k] / c[k];
                a[k] = c[k];
                double temp = a[k + 1];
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

    if (fabs(a[*n - 1]) <= scale1 * tl && in[*n - 1] == 0) {
        in[*n - 1] = *n;
    }
}
