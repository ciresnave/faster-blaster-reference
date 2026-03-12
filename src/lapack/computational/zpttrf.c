#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* ZPTTRF - Cholesky factorization of double complex Hermitian positive definite tridiagonal. */
LAPACK_KERNEL FBR_EXPORT void zpttrf_(int *n, double *d, double _Complex *e, int *info) {
    int n_val = *n;
    *info = 0;
    if (n_val <= 0) return;

    for (int i = 0; i < n_val - 1; i++) {
        if (d[i] <= 0.0) {
            *info = i + 1;
            return;
        }
        double inv_d = 1.0 / d[i];
        __real__(e[i]) *= inv_d;
        __imag__(e[i]) *= inv_d;
        double e_re = __real__(e[i]), e_im = __imag__(e[i]);
        d[i+1] -= (e_re*e_re + e_im*e_im) * d[i];
    }
    if (d[n_val-1] <= 0.0) {
        *info = n_val;
    }
}

FBR_EXPORT void zpttrf(int *n, double *d, double _Complex *e, int *info) {
    zpttrf_(n, d, e, info);
}
