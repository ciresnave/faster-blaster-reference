#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* ZPBTRF_ - Cholesky factorization of double complex Hermitian positive-definite banded matrix */
/* Band storage: AB[k + j*ldab] = A[j+k, j] for k=0,...,kd (lower triangular form) */
LAPACK_KERNEL FBR_EXPORT void zpbtrf_(const char *uplo, const int *n, const int *kd,
    double _Complex *ab, const int *ldab, int *info) {
    int n_val = *n, kd_val = *kd, ldab_val = *ldab;
    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');
    *info = 0;
    if (n_val < 0) { *info = -2; return; }
    if (kd_val < 0) { *info = -3; return; }
    if (n_val == 0) return;

    if (is_lower) {
        for (int j = 0; j < n_val; j++) {
            int km = (kd_val < n_val-1-j) ? kd_val : n_val-1-j;
            /* Diagonal is real: ajj -= sum |L[j,k]|^2 */
            double ajj = __real__(ab[0 + j*ldab_val]);
            for (int kk = (j-kd_val > 0) ? j-kd_val : 0; kk < j; kk++) {
                double lr = __real__(ab[(j-kk) + kk*ldab_val]);
                double li = __imag__(ab[(j-kk) + kk*ldab_val]);
                ajj -= lr*lr + li*li;
            }
            if (ajj <= (double)0) { *info = j+1; return; }
            __real__(ab[0 + j*ldab_val]) = (double)sqrt(ajj);
            __imag__(ab[0 + j*ldab_val]) = (double)0;
            /* Scale subcolumn: L[j+k,j] /= real(L[j,j]) */
            double inv = (double)1 / __real__(ab[0 + j*ldab_val]);
            for (int k = 1; k <= km; k++) {
                __real__(ab[k + j*ldab_val]) *= inv;
                __imag__(ab[k + j*ldab_val]) *= inv;
            }
            /* Update trailing: A[j+i1,j+i2] -= L[j+i1,j] * conj(L[j+i2,j]) */
            for (int i2 = 1; i2 <= km; i2++) {
                double lji2r =  __real__(ab[i2 + j*ldab_val]);
                double lji2i = -__imag__(ab[i2 + j*ldab_val]); /* conj */
                for (int i1 = i2; i1 <= km; i1++) {
                    double lji1r = __real__(ab[i1 + j*ldab_val]);
                    double lji1i = __imag__(ab[i1 + j*ldab_val]);
                    __real__(ab[(i1-i2) + (j+i2)*ldab_val]) -= lji1r*lji2r - lji1i*lji2i;
                    __imag__(ab[(i1-i2) + (j+i2)*ldab_val]) -= lji1r*lji2i + lji1i*lji2r;
                }
            }
        }
    } else {
        /* Upper form: A = U^H * U */
        for (int j = 0; j < n_val; j++) {
            int km = (kd_val < j) ? kd_val : j;
            double ajj = __real__(ab[kd_val + j*ldab_val]);
            for (int k = 1; k <= km; k++) {
                double ur = __real__(ab[(kd_val-k) + j*ldab_val]);
                double ui = __imag__(ab[(kd_val-k) + j*ldab_val]);
                ajj -= ur*ur + ui*ui;
            }
            if (ajj <= (double)0) { *info = j+1; return; }
            __real__(ab[kd_val + j*ldab_val]) = (double)sqrt(ajj);
            __imag__(ab[kd_val + j*ldab_val]) = (double)0;
            double inv = (double)1 / __real__(ab[kd_val + j*ldab_val]);
            int km2 = (kd_val < n_val-1-j) ? kd_val : n_val-1-j;
            for (int k = 1; k <= km2; k++) {
                __real__(ab[(kd_val-k) + (j+k)*ldab_val]) *= inv;
                __imag__(ab[(kd_val-k) + (j+k)*ldab_val]) *= inv;
            }
            for (int k1 = 1; k1 <= km2; k1++) {
                double uk1r =  __real__(ab[(kd_val-k1) + (j+k1)*ldab_val]);
                double uk1i = -__imag__(ab[(kd_val-k1) + (j+k1)*ldab_val]); /* conj */
                for (int k2 = k1; k2 <= km2; k2++) {
                    double uk2r = __real__(ab[(kd_val-k2) + (j+k2)*ldab_val]);
                    double uk2i = __imag__(ab[(kd_val-k2) + (j+k2)*ldab_val]);
                    __real__(ab[(kd_val-(k2-k1)) + (j+k1)*ldab_val]) -= uk2r*uk1r - uk2i*uk1i;
                    __imag__(ab[(kd_val-(k2-k1)) + (j+k1)*ldab_val]) -= uk2r*uk1i + uk2i*uk1r;
                }
            }
        }
    }
}

FBR_EXPORT void zpbtrf(const char *uplo, const int *n, const int *kd,
    double _Complex *ab, const int *ldab, int *info) {
    zpbtrf_(uplo, n, kd, ab, ldab, info);
}
