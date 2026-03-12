#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* ZGETRI - Invert matrix using ZGETRF factorization */
LAPACK_KERNEL FBR_EXPORT void zgetri_(int *n, double _Complex *a, int *lda,
    const int *ipiv, double _Complex *work, int *lwork, int *info) {
    (void)work; (void)lwork;
    int nn = *n, lda_val = *lda;
    *info = 0;
    if (nn < 0) { *info = -1; return; }
    if (nn == 0) return;

    for (int j = nn-1; j >= 0; j--) {
        double dr = __real__(a[j + j*lda_val]), di = __imag__(a[j + j*lda_val]);
        double denom = dr*dr + di*di;
        if (denom == 0.0) { *info = j+1; return; }
        __real__(a[j + j*lda_val]) =  dr/denom;
        __imag__(a[j + j*lda_val]) = -di/denom;
        double inv_ujjr = __real__(a[j + j*lda_val]);
        double inv_ujji = __imag__(a[j + j*lda_val]);

        for (int i = j-1; i >= 0; i--) {
            double sr = 0.0, si = 0.0;
            for (int k = i+1; k <= j; k++) {
                double ukjr = __real__(a[k + j*lda_val]), ukji = __imag__(a[k + j*lda_val]);
                double uikr = __real__(a[i + k*lda_val]), uiki = __imag__(a[i + k*lda_val]);
                sr -= uikr*ukjr - uiki*ukji;
                si -= uikr*ukji + uiki*ukjr;
            }
            __real__(a[i + j*lda_val]) = sr*inv_ujjr - si*inv_ujji;
            __imag__(a[i + j*lda_val]) = sr*inv_ujji + si*inv_ujjr;
        }
    }

    for (int k = nn-2; k >= 0; k--) {
        for (int i = k+1; i < nn; i++) {
            double lr = __real__(a[i + k*lda_val]), li = __imag__(a[i + k*lda_val]);
            for (int j = 0; j < nn; j++) {
                double xr = __real__(a[k + j*lda_val]), xi = __imag__(a[k + j*lda_val]);
                __real__(a[i + j*lda_val]) -= lr*xr - li*xi;
                __imag__(a[i + j*lda_val]) -= lr*xi + li*xr;
            }
        }
    }

    for (int i = nn-1; i >= 0; i--) {
        int ip = ipiv[i] - 1;
        if (ip != i) {
            for (int j = 0; j < nn; j++) {
                double _Complex tmp = a[i + j*lda_val];
                a[i + j*lda_val] = a[ip + j*lda_val];
                a[ip + j*lda_val] = tmp;
            }
        }
    }
}

FBR_EXPORT void zgetri(int *n, double _Complex *a, int *lda,
    const int *ipiv, double _Complex *work, int *lwork, int *info) {
    zgetri_(n, a, lda, ipiv, work, lwork, info);
}
