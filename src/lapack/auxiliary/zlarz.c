#include "blas_complex.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void zlarz_(char *side, int *m, int *n, int *l, double _Complex *v, int *incv,
                                  double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work) {
    int start;
    int ldc_val;
    double _Complex tau_val;

    if (!side || !m || !n || !l || !v || !incv || !tau || !c || !ldc || !work) {
        return;
    }

    if (*m <= 0 || *n <= 0 || *l <= 0 || *incv == 0) {
        return;
    }

    tau_val = *tau;
    if (tau_val == cset(0.0, 0.0)) {
        return;
    }

    ldc_val = *ldc;
    if (*side == 'L' || *side == 'l') {
        start = *m - *l;
        for (int col = 0; col < *n; ++col) {
            double _Complex sum = c[col * ldc_val];
            for (int row = 0; row < *l; ++row) {
                sum += conj(v[row * (*incv)]) * c[start + row + col * ldc_val];
            }
            work[col] = sum;
        }

        for (int col = 0; col < *n; ++col) {
            c[col * ldc_val] -= tau_val * work[col];
            for (int row = 0; row < *l; ++row) {
                c[start + row + col * ldc_val] -= tau_val * v[row * (*incv)] * work[col];
            }
        }
    } else {
        start = *n - *l;
        for (int row = 0; row < *m; ++row) {
            double _Complex sum = c[row];
            for (int col = 0; col < *l; ++col) {
                sum += c[row + (start + col) * ldc_val] * v[col * (*incv)];
            }
            work[row] = sum;
        }

        for (int row = 0; row < *m; ++row) {
            c[row] -= tau_val * work[row];
            for (int col = 0; col < *l; ++col) {
                c[row + (start + col) * ldc_val] -= tau_val * work[row] * conj(v[col * (*incv)]);
            }
        }
    }
}
