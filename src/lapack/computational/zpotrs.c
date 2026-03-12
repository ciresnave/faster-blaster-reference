#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* ZPOTRS - Solve complex double Hermitian positive-definite system using ZPOTRF factorization */
LAPACK_KERNEL FBR_EXPORT void zpotrs_(const char *uplo, const int *n, const int *nrhs,
    const double _Complex *A, const int *lda, double _Complex *B, const int *ldb, int *info) {
    int n_val = *n, nrhs_val = *nrhs, lda_val = *lda, ldb_val = *ldb;
    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');
    *info = 0;
    if (n_val < 0) { *info = -2; return; }
    if (nrhs_val < 0) { *info = -3; return; }
    if (n_val == 0 || nrhs_val == 0) return;

    if (is_lower) {
        /* Solve L*Y = B */
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &B[j*ldb_val];
            for (int i = 0; i < n_val; i++) {
                double xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = 0; k < i; k++) {
                    double lr = __real__(A[i + k*lda_val]), li = __imag__(A[i + k*lda_val]);
                    double br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= lr*br - li*bi;
                    xi -= lr*bi + li*br;
                }
                double lii = __real__(A[i + i*lda_val]);
                __real__(bj[i]) = xr / lii;
                __imag__(bj[i]) = xi / lii;
            }
        }
        /* Solve L^H*X = Y */
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &B[j*ldb_val];
            for (int i = n_val-1; i >= 0; i--) {
                double xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = i+1; k < n_val; k++) {
                    double lr =  __real__(A[k + i*lda_val]);
                    double li = -__imag__(A[k + i*lda_val]);
                    double br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= lr*br - li*bi;
                    xi -= lr*bi + li*br;
                }
                double lii = __real__(A[i + i*lda_val]);
                __real__(bj[i]) = xr / lii;
                __imag__(bj[i]) = xi / lii;
            }
        }
    } else {
        /* Solve U^H*Y = B */
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &B[j*ldb_val];
            for (int i = 0; i < n_val; i++) {
                double xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = 0; k < i; k++) {
                    double ur =  __real__(A[k + i*lda_val]);
                    double ui = -__imag__(A[k + i*lda_val]);
                    double br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= ur*br - ui*bi;
                    xi -= ur*bi + ui*br;
                }
                double uii = __real__(A[i + i*lda_val]);
                __real__(bj[i]) = xr / uii;
                __imag__(bj[i]) = xi / uii;
            }
        }
        /* Solve U*X = Y */
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &B[j*ldb_val];
            for (int i = n_val-1; i >= 0; i--) {
                double xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = i+1; k < n_val; k++) {
                    double ur = __real__(A[i + k*lda_val]), ui = __imag__(A[i + k*lda_val]);
                    double br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= ur*br - ui*bi;
                    xi -= ur*bi + ui*br;
                }
                double uii = __real__(A[i + i*lda_val]);
                __real__(bj[i]) = xr / uii;
                __imag__(bj[i]) = xi / uii;
            }
        }
    }
}

FBR_EXPORT void zpotrs(const char *uplo, const int *n, const int *nrhs,
    const double _Complex *A, const int *lda, double _Complex *B, const int *ldb, int *info) {
    zpotrs_(uplo, n, nrhs, A, lda, B, ldb, info);
}
