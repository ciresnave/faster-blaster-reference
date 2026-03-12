#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* ZPPTRS_ - Solve using zpptrf_ factorization (complex Hermitian positive-definite packed) */
LAPACK_KERNEL FBR_EXPORT void zpptrs_(const char *uplo, const int *n, const int *nrhs,
    const double _Complex *ap, double _Complex *b, const int *ldb, int *info) {
    int n_val = *n, nrhs_val = *nrhs, ldb_val = *ldb;
    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');
    *info = 0;
    if (n_val < 0) { *info = -2; return; }
    if (nrhs_val < 0) { *info = -3; return; }
    if (n_val == 0 || nrhs_val == 0) return;

    if (!is_lower) {
        /* U^H * Y = B (diagonal is real) */
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &b[j*ldb_val];
            for (int k = 0; k < n_val; k++) {
                double diag = __real__(ap[k*(k+1)/2 + k]);
                __real__(bj[k]) /= diag;
                __imag__(bj[k]) /= diag;
                for (int i = k+1; i < n_val; i++) {
                    /* conj(U[k,i]) * bj[k] */
                    double ur =  __real__(ap[i*(i+1)/2 + k]);
                    double ui = -__imag__(ap[i*(i+1)/2 + k]);
                    double xr = __real__(bj[k]), xi = __imag__(bj[k]);
                    __real__(bj[i]) -= ur*xr - ui*xi;
                    __imag__(bj[i]) -= ur*xi + ui*xr;
                }
            }
        }
        /* U * X = Y */
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &b[j*ldb_val];
            for (int k = n_val-1; k >= 0; k--) {
                for (int i = k+1; i < n_val; i++) {
                    double ur = __real__(ap[i*(i+1)/2 + k]);
                    double ui = __imag__(ap[i*(i+1)/2 + k]);
                    double xr = __real__(bj[i]), xi = __imag__(bj[i]);
                    __real__(bj[k]) -= ur*xr - ui*xi;
                    __imag__(bj[k]) -= ur*xi + ui*xr;
                }
                double diag = __real__(ap[k*(k+1)/2 + k]);
                __real__(bj[k]) /= diag;
                __imag__(bj[k]) /= diag;
            }
        }
    } else {
        /* Lower packed: L * Y = B */
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &b[j*ldb_val];
            for (int k = 0; k < n_val; k++) {
                int kstart = k*(2*n_val-k-1)/2;
                double diag = __real__(ap[kstart]);
                __real__(bj[k]) /= diag;
                __imag__(bj[k]) /= diag;
                for (int i = k+1; i < n_val; i++) {
                    double lr = __real__(ap[kstart + (i-k)]);
                    double li = __imag__(ap[kstart + (i-k)]);
                    double xr = __real__(bj[k]), xi = __imag__(bj[k]);
                    __real__(bj[i]) -= lr*xr - li*xi;
                    __imag__(bj[i]) -= lr*xi + li*xr;
                }
            }
        }
        /* L^H * X = Y */
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &b[j*ldb_val];
            for (int k = n_val-1; k >= 0; k--) {
                int kstart = k*(2*n_val-k-1)/2;
                for (int i = k+1; i < n_val; i++) {
                    /* conj(L[i,k]) */
                    double lr =  __real__(ap[kstart + (i-k)]);
                    double li = -__imag__(ap[kstart + (i-k)]);
                    double xr = __real__(bj[i]), xi = __imag__(bj[i]);
                    __real__(bj[k]) -= lr*xr - li*xi;
                    __imag__(bj[k]) -= lr*xi + li*xr;
                }
                double diag = __real__(ap[kstart]);
                __real__(bj[k]) /= diag;
                __imag__(bj[k]) /= diag;
            }
        }
    }
}

FBR_EXPORT void zpptrs(const char *uplo, const int *n, const int *nrhs,
    const double _Complex *ap, double _Complex *b, const int *ldb, int *info) {
    zpptrs_(uplo, n, nrhs, ap, b, ldb, info);
}
