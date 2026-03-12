#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* CGTTRS - Solve complex general tridiagonal system using LU factorization from CGTTRF */
LAPACK_KERNEL FBR_EXPORT void cgttrs_(const char *trans, const int *n, const int *nrhs,
    float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *du2,
    const int *ipiv, float _Complex *B, const int *ldb, int *info) {
    int n_val = *n, nrhs_val = *nrhs, ldb_val = *ldb;
    *info = 0;
    if (n_val <= 0 || nrhs_val <= 0) return;

    /* Apply permutations */
    for (int i = 0; i < n_val; i++) {
        int piv = ipiv[i] - 1;
        if (piv != i) {
            for (int j = 0; j < nrhs_val; j++) {
                float _Complex tmp = B[i + j * ldb_val];
                B[i + j * ldb_val] = B[piv + j * ldb_val];
                B[piv + j * ldb_val] = tmp;
            }
        }
    }

    /* Forward substitution L*y = b */
    for (int i = 0; i < n_val - 1; i++) {
        for (int j = 0; j < nrhs_val; j++) {
            float br_re = __real__(B[i + j*ldb_val]),   br_im = __imag__(B[i + j*ldb_val]);
            float dl_re = __real__(dl[i]),              dl_im = __imag__(dl[i]);
            __real__(B[i+1 + j*ldb_val]) -= dl_re*br_re - dl_im*br_im;
            __imag__(B[i+1 + j*ldb_val]) -= dl_re*br_im + dl_im*br_re;
        }
    }

    /* Back substitution U*x = y (D diagonal, du superdiag, du2 second superdiag) */
    for (int j = 0; j < nrhs_val; j++) {
        /* Divide last row by d[n-1] */
        {
            float d_re = __real__(d[n_val-1]), d_im = __imag__(d[n_val-1]);
            float denom = d_re*d_re + d_im*d_im;
            float b_re = __real__(B[n_val-1 + j*ldb_val]);
            float b_im = __imag__(B[n_val-1 + j*ldb_val]);
            __real__(B[n_val-1 + j*ldb_val]) = (b_re*d_re + b_im*d_im) / denom;
            __imag__(B[n_val-1 + j*ldb_val]) = (b_im*d_re - b_re*d_im) / denom;
        }
        if (n_val > 1) {
            /* Row n-2 uses du[n-2] */
            float b_re = __real__(B[n_val-2 + j*ldb_val]) - (__real__(du[n_val-2])*__real__(B[n_val-1 + j*ldb_val]) - __imag__(du[n_val-2])*__imag__(B[n_val-1 + j*ldb_val]));
            float b_im = __imag__(B[n_val-2 + j*ldb_val]) - (__real__(du[n_val-2])*__imag__(B[n_val-1 + j*ldb_val]) + __imag__(du[n_val-2])*__real__(B[n_val-1 + j*ldb_val]));
            float d_re = __real__(d[n_val-2]), d_im = __imag__(d[n_val-2]);
            float denom = d_re*d_re + d_im*d_im;
            __real__(B[n_val-2 + j*ldb_val]) = (b_re*d_re + b_im*d_im) / denom;
            __imag__(B[n_val-2 + j*ldb_val]) = (b_im*d_re - b_re*d_im) / denom;
        }
        for (int i = n_val - 3; i >= 0; i--) {
            float bx_re = __real__(B[i+1 + j*ldb_val]), bx_im = __imag__(B[i+1 + j*ldb_val]);
            float by_re = __real__(B[i+2 + j*ldb_val]), by_im = __imag__(B[i+2 + j*ldb_val]);
            float b_re = __real__(B[i + j*ldb_val])
                - (__real__(du[i])*bx_re - __imag__(du[i])*bx_im)
                - (__real__(du2[i])*by_re - __imag__(du2[i])*by_im);
            float b_im = __imag__(B[i + j*ldb_val])
                - (__real__(du[i])*bx_im + __imag__(du[i])*bx_re)
                - (__real__(du2[i])*by_im + __imag__(du2[i])*by_re);
            float d_re = __real__(d[i]), d_im = __imag__(d[i]);
            float denom = d_re*d_re + d_im*d_im;
            __real__(B[i + j*ldb_val]) = (b_re*d_re + b_im*d_im) / denom;
            __imag__(B[i + j*ldb_val]) = (b_im*d_re - b_re*d_im) / denom;
        }
    }
}

FBR_EXPORT void cgttrs(const char *trans, const int *n, const int *nrhs,
    float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *du2,
    const int *ipiv, float _Complex *B, const int *ldb, int *info) {
    cgttrs_(trans, n, nrhs, dl, d, du, du2, ipiv, B, ldb, info);
}
