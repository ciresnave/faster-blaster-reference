#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* CPTTRF - Cholesky factorization of complex Hermitian positive definite tridiagonal matrix.
   d (real) is the diagonal; e (complex) is the subdiagonal. */
LAPACK_KERNEL FBR_EXPORT void cpttrf_(int *n, float *d, float _Complex *e, int *info) {
    int n_val = *n;
    *info = 0;
    if (n_val <= 0) return;

    for (int i = 0; i < n_val - 1; i++) {
        if (d[i] <= 0.0f) {
            *info = i + 1;
            return;
        }
        /* e[i] = e[i] / d[i]  (complex / real) */
        float inv_d = 1.0f / d[i];
        __real__(e[i]) *= inv_d;
        __imag__(e[i]) *= inv_d;
        /* d[i+1] -= |e[i]|^2 * d[i] = (e[i]*d[i]) * conj(e[i]) */
        float e_re = __real__(e[i]), e_im = __imag__(e[i]);
        d[i+1] -= (e_re*e_re + e_im*e_im) * d[i];
    }
    if (d[n_val-1] <= 0.0f) {
        *info = n_val;
    }
}

FBR_EXPORT void cpttrf(int *n, float *d, float _Complex *e, int *info) {
    cpttrf_(n, d, e, info);
}
