#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* CGTTRF - LU factorization of complex general tridiagonal matrix with partial pivoting */
LAPACK_KERNEL FBR_EXPORT void cgttrf_(int *n, float _Complex *dl, float _Complex *d,
    float _Complex *du, float _Complex *du2, int *ipiv, int *info) {
    int n_val = *n;
    *info = 0;
    if (n_val < 0) { *info = -1; return; }
    if (n_val == 0) return;

    /* Initialize du2 to zero */
    for (int i = 0; i < n_val - 2; i++) {
        __real__(du2[i]) = 0.0f;
        __imag__(du2[i]) = 0.0f;
    }

    for (int i = 0; i < n_val; i++) {
        ipiv[i] = i + 1; /* 1-based */

        if (i + 1 < n_val) {
            float dl_abs2 = __real__(dl[i]) * __real__(dl[i]) + __imag__(dl[i]) * __imag__(dl[i]);
            float d_abs2  = __real__(d[i])  * __real__(d[i])  + __imag__(d[i])  * __imag__(d[i]);

            if (dl_abs2 > d_abs2) {
                float _Complex tmp = d[i];
                d[i] = dl[i];
                dl[i] = tmp;
                ipiv[i] = i + 2;

                if (i + 1 < n_val - 1) {
                    du2[i] = du[i];
                    du[i] = du[i + 1];
                }
            }
        }

        float d_abs2 = __real__(d[i]) * __real__(d[i]) + __imag__(d[i]) * __imag__(d[i]);
        if (d_abs2 == 0.0f) {
            if (*info == 0) *info = i + 1;
            return;
        }

        if (i + 1 < n_val) {
            float denom = d_abs2;
            float dl_re = __real__(dl[i]), dl_im = __imag__(dl[i]);
            float d_re  = __real__(d[i]),  d_im  = __imag__(d[i]);
            __real__(dl[i]) = (dl_re * d_re + dl_im * d_im) / denom;
            __imag__(dl[i]) = (dl_im * d_re - dl_re * d_im) / denom;

            float mul_re = __real__(dl[i]) * __real__(du[i]) - __imag__(dl[i]) * __imag__(du[i]);
            float mul_im = __real__(dl[i]) * __imag__(du[i]) + __imag__(dl[i]) * __real__(du[i]);
            __real__(d[i+1]) -= mul_re;
            __imag__(d[i+1]) -= mul_im;
        }
    }
}

FBR_EXPORT void cgttrf(int *n, float _Complex *dl, float _Complex *d,
    float _Complex *du, float _Complex *du2, int *ipiv, int *info) {
    cgttrf_(n, dl, d, du, du2, ipiv, info);
}
