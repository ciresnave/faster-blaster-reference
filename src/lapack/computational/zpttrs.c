#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* ZPTTRS - Solve double complex Hermitian positive definite tridiagonal system. */
LAPACK_KERNEL FBR_EXPORT void zpttrs_(const char *uplo, const int *n, const int *nrhs,
    const double *d, const double _Complex *e, double _Complex *B, const int *ldb, int *info) {
    char uplo_val = *uplo;
    int n_val = *n, nrhs_val = *nrhs, ldb_val = *ldb;
    *info = 0;

    if (uplo_val != 'L' && uplo_val != 'l' && uplo_val != 'U' && uplo_val != 'u') {
        *info = -1;
        return;
    }
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (nrhs_val < 0) {
        *info = -3;
        return;
    }
    if (ldb_val < ((n_val > 1) ? n_val : 1)) {
        *info = -7;
        return;
    }
    if (n_val == 0 || nrhs_val == 0) {
        return;
    }

    for (int j = 0; j < nrhs_val; j++) {
        if (uplo_val == 'L' || uplo_val == 'l') {
            for (int i = 1; i < n_val; i++) {
                double e_re = __real__(e[i - 1]);
                double e_im = __imag__(e[i - 1]);
                double b_re = __real__(B[i - 1 + j * ldb_val]);
                double b_im = __imag__(B[i - 1 + j * ldb_val]);

                __real__(B[i + j * ldb_val]) -= e_re * b_re - e_im * b_im;
                __imag__(B[i + j * ldb_val]) -= e_re * b_im + e_im * b_re;
            }
        } else {
            for (int i = 1; i < n_val; i++) {
                double e_re = __real__(e[i - 1]);
                double e_im = -__imag__(e[i - 1]);
                double b_re = __real__(B[i - 1 + j * ldb_val]);
                double b_im = __imag__(B[i - 1 + j * ldb_val]);

                __real__(B[i + j * ldb_val]) -= e_re * b_re - e_im * b_im;
                __imag__(B[i + j * ldb_val]) -= e_re * b_im + e_im * b_re;
            }
        }

        for (int i = 0; i < n_val; i++) {
            if (d[i] != 0.0) {
                double inv_d = 1.0 / d[i];
                __real__(B[i + j * ldb_val]) *= inv_d;
                __imag__(B[i + j * ldb_val]) *= inv_d;
            }
        }

        if (uplo_val == 'L' || uplo_val == 'l') {
            for (int i = n_val - 2; i >= 0; i--) {
                double e_re = __real__(e[i]);
                double e_im = -__imag__(e[i]);
                double b_re = __real__(B[i + 1 + j * ldb_val]);
                double b_im = __imag__(B[i + 1 + j * ldb_val]);

                __real__(B[i + j * ldb_val]) -= e_re * b_re - e_im * b_im;
                __imag__(B[i + j * ldb_val]) -= e_re * b_im + e_im * b_re;
            }
        } else {
            for (int i = n_val - 2; i >= 0; i--) {
                double e_re = __real__(e[i]);
                double e_im = __imag__(e[i]);
                double b_re = __real__(B[i + 1 + j * ldb_val]);
                double b_im = __imag__(B[i + 1 + j * ldb_val]);

                __real__(B[i + j * ldb_val]) -= e_re * b_re - e_im * b_im;
                __imag__(B[i + j * ldb_val]) -= e_re * b_im + e_im * b_re;
            }
        }
    }
}

