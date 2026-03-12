#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* ZPTTRS - Solve double complex Hermitian positive definite tridiagonal system. */
LAPACK_KERNEL FBR_EXPORT void zpttrs_(const char *uplo, const int *n, const int *nrhs,
    const double *d, const double _Complex *e, double _Complex *B, const int *ldb, int *info) {
    int n_val = *n, nrhs_val = *nrhs, ldb_val = *ldb;
    *info = 0;
    if (n_val <= 0 || nrhs_val <= 0) return;

    for (int j = 0; j < nrhs_val; j++) {
        for (int i = 1; i < n_val; i++) {
            double e_re = __real__(e[i-1]), e_im = __imag__(e[i-1]);
            double b_re = __real__(B[i-1 + j*ldb_val]), b_im = __imag__(B[i-1 + j*ldb_val]);
            __real__(B[i + j*ldb_val]) -= e_re*b_re - e_im*b_im;
            __imag__(B[i + j*ldb_val]) -= e_re*b_im + e_im*b_re;
        }
        for (int i = 0; i < n_val; i++) {
            if (d[i] != 0.0) {
                double inv_d = 1.0 / d[i];
                __real__(B[i + j*ldb_val]) *= inv_d;
                __imag__(B[i + j*ldb_val]) *= inv_d;
            }
        }
        for (int i = n_val - 2; i >= 0; i--) {
            double ce_re =  __real__(e[i]), ce_im = -__imag__(e[i]);
            double b_re = __real__(B[i+1 + j*ldb_val]), b_im = __imag__(B[i+1 + j*ldb_val]);
            __real__(B[i + j*ldb_val]) -= ce_re*b_re - ce_im*b_im;
            __imag__(B[i + j*ldb_val]) -= ce_re*b_im + ce_im*b_re;
        }
    }
}

FBR_EXPORT void zpttrs(const char *uplo, const int *n, const int *nrhs,
    const double *d, const double _Complex *e, double _Complex *B, const int *ldb, int *info) {
    zpttrs_(uplo, n, nrhs, d, e, B, ldb, info);
}
