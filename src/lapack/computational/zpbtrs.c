#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* ZPBTRS_ - Solve using zpbtrf_ factorization (complex Hermitian positive-definite banded) */
LAPACK_KERNEL FBR_EXPORT void zpbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs,
    const double _Complex *ab, const int *ldab, double _Complex *b, const int *ldb, int *info) {
    int n_val = *n, kd_val = *kd, nrhs_val = *nrhs, ldab_val = *ldab, ldb_val = *ldb;
    *info = 0;
    if (!uplo || (uplo[0] != 'U' && uplo[0] != 'u' && uplo[0] != 'L' && uplo[0] != 'l')) {
        *info = -1;
        return;
    }
    if (n_val < 0) { *info = -2; return; }
    if (kd_val < 0) { *info = -3; return; }
    if (nrhs_val < 0) { *info = -4; return; }
    if (ldab_val < kd_val + 1) {
        *info = -6;
        return;
    }
    if (ldb_val < (n_val > 1 ? n_val : 1)) {
        *info = -8;
        return;
    }
    if (n_val == 0 || nrhs_val == 0) return;

    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');

    if (is_lower) {
        /* Solve L*Y = B (diagonal is real) */
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &b[j*ldb_val];
            for (int k = 0; k < n_val; k++) {
                double diag = __real__(ab[0 + k*ldab_val]);
                __real__(bj[k]) /= diag;
                __imag__(bj[k]) /= diag;
                int km = (kd_val < n_val-1-k) ? kd_val : n_val-1-k;
                for (int i = 1; i <= km; i++) {
                    double lr = __real__(ab[i + k*ldab_val]), li = __imag__(ab[i + k*ldab_val]);
                    double xr = __real__(bj[k]), xi = __imag__(bj[k]);
                    __real__(bj[k+i]) -= lr*xr - li*xi;
                    __imag__(bj[k+i]) -= lr*xi + li*xr;
                }
            }
        }
        /* Solve L^H*X = Y */
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &b[j*ldb_val];
            for (int k = n_val-1; k >= 0; k--) {
                int km = (kd_val < n_val-1-k) ? kd_val : n_val-1-k;
                for (int i = 1; i <= km; i++) {
                    /* conj(L[k+i,k]) */
                    double lr =  __real__(ab[i + k*ldab_val]);
                    double li = -__imag__(ab[i + k*ldab_val]);
                    double xr = __real__(bj[k+i]), xi = __imag__(bj[k+i]);
                    __real__(bj[k]) -= lr*xr - li*xi;
                    __imag__(bj[k]) -= lr*xi + li*xr;
                }
                double diag = __real__(ab[0 + k*ldab_val]);
                __real__(bj[k]) /= diag;
                __imag__(bj[k]) /= diag;
            }
        }
    } else {
        /* Solve U^H*Y = B */
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &b[j*ldb_val];
            for (int k = 0; k < n_val; k++) {
                int km = (kd_val < k) ? kd_val : k;
                for (int i = 1; i <= km; i++) {
                    /* conj(U[k-i,k]) */
                    double ur =  __real__(ab[(kd_val-i) + k*ldab_val]);
                    double ui = -__imag__(ab[(kd_val-i) + k*ldab_val]);
                    double xr = __real__(bj[k-i]), xi = __imag__(bj[k-i]);
                    __real__(bj[k]) -= ur*xr - ui*xi;
                    __imag__(bj[k]) -= ur*xi + ui*xr;
                }
                double diag = __real__(ab[kd_val + k*ldab_val]);
                __real__(bj[k]) /= diag;
                __imag__(bj[k]) /= diag;
            }
        }
        /* Solve U*X = Y */
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &b[j*ldb_val];
            for (int k = n_val-1; k >= 0; k--) {
                double diag = __real__(ab[kd_val + k*ldab_val]);
                __real__(bj[k]) /= diag;
                __imag__(bj[k]) /= diag;
                int km = (kd_val < k) ? kd_val : k;
                for (int i = 1; i <= km; i++) {
                    double ur = __real__(ab[(kd_val-i) + k*ldab_val]);
                    double ui = __imag__(ab[(kd_val-i) + k*ldab_val]);
                    double xr = __real__(bj[k]), xi = __imag__(bj[k]);
                    __real__(bj[k-i]) -= ur*xr - ui*xi;
                    __imag__(bj[k-i]) -= ur*xi + ui*xr;
                }
            }
        }
    }
}

