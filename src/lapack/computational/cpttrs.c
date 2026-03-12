#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* CPTTRS - Solve complex Hermitian positive definite tridiagonal system
   using factorization from CPTTRF. */
LAPACK_KERNEL FBR_EXPORT void cpttrs_(const char *uplo, const int *n, const int *nrhs,
    const float *d, const float _Complex *e, float _Complex *B, const int *ldb, int *info) {
    int n_val = *n, nrhs_val = *nrhs, ldb_val = *ldb;
    *info = 0;
    if (n_val <= 0 || nrhs_val <= 0) return;

    for (int j = 0; j < nrhs_val; j++) {
        /* Forward: L*y = b, where L has subdiagonal e */
        for (int i = 1; i < n_val; i++) {
            float e_re = __real__(e[i-1]), e_im = __imag__(e[i-1]);
            float b_re = __real__(B[i-1 + j*ldb_val]), b_im = __imag__(B[i-1 + j*ldb_val]);
            __real__(B[i + j*ldb_val]) -= e_re*b_re - e_im*b_im;
            __imag__(B[i + j*ldb_val]) -= e_re*b_im + e_im*b_re;
        }
        /* Scale by D (real diagonal) */
        for (int i = 0; i < n_val; i++) {
            if (d[i] != 0.0f) {
                float inv_d = 1.0f / d[i];
                __real__(B[i + j*ldb_val]) *= inv_d;
                __imag__(B[i + j*ldb_val]) *= inv_d;
            }
        }
        /* Backward: L^H*x = y, where L^H has superdiagonal conj(e) */
        for (int i = n_val - 2; i >= 0; i--) {
            /* B[i] -= conj(e[i]) * B[i+1] */
            float ce_re =  __real__(e[i]), ce_im = -__imag__(e[i]);  /* conj(e[i]) */
            float b_re = __real__(B[i+1 + j*ldb_val]), b_im = __imag__(B[i+1 + j*ldb_val]);
            __real__(B[i + j*ldb_val]) -= ce_re*b_re - ce_im*b_im;
            __imag__(B[i + j*ldb_val]) -= ce_re*b_im + ce_im*b_re;
        }
    }
}

FBR_EXPORT void cpttrs(const char *uplo, const int *n, const int *nrhs,
    const float *d, const float _Complex *e, float _Complex *B, const int *ldb, int *info) {
    cpttrs_(uplo, n, nrhs, d, e, B, ldb, info);
}
