#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* CGETRI - Invert matrix using CGETRF factorization */
LAPACK_KERNEL FBR_EXPORT void cgetri_(int *n, float _Complex *a, int *lda,
    const int *ipiv, float _Complex *work, int *lwork, int *info) {
    (void)work; (void)lwork;
    int nn = *n, lda_val = *lda;
    *info = 0;
    if (nn < 0) { *info = -1; return; }
    if (nn == 0) return;

    /* Invert upper triangular U in-place */
    for (int j = nn-1; j >= 0; j--) {
        float dr = __real__(a[j + j*lda_val]), di = __imag__(a[j + j*lda_val]);
        float denom = dr*dr + di*di;
        if (denom == 0.0f) { *info = j+1; return; }
        __real__(a[j + j*lda_val]) =  dr/denom;
        __imag__(a[j + j*lda_val]) = -di/denom;
        float inv_ujjr = __real__(a[j + j*lda_val]);
        float inv_ujji = __imag__(a[j + j*lda_val]);

        for (int i = j-1; i >= 0; i--) {
            float sr = 0.0f, si = 0.0f;
            for (int k = i+1; k <= j; k++) {
                float ukjr = __real__(a[k + j*lda_val]), ukji = __imag__(a[k + j*lda_val]);
                float uikr = __real__(a[i + k*lda_val]), uiki = __imag__(a[i + k*lda_val]);
                sr -= uikr*ukjr - uiki*ukji;
                si -= uikr*ukji + uiki*ukjr;
            }
            __real__(a[i + j*lda_val]) = sr*inv_ujjr - si*inv_ujji;
            __imag__(a[i + j*lda_val]) = sr*inv_ujji + si*inv_ujjr;
        }
    }

    /* Multiply U^{-1} * L^{-1}: compute inv(A) = inv(U) * inv(L) */
    for (int k = nn-2; k >= 0; k--) {
        for (int i = k+1; i < nn; i++) {
            float lr = __real__(a[i + k*lda_val]), li = __imag__(a[i + k*lda_val]);
            for (int j = 0; j < nn; j++) {
                float xr = __real__(a[k + j*lda_val]), xi = __imag__(a[k + j*lda_val]);
                __real__(a[i + j*lda_val]) -= lr*xr - li*xi;
                __imag__(a[i + j*lda_val]) -= lr*xi + li*xr;
            }
        }
    }

    /* Apply column permutations */
    for (int i = nn-1; i >= 0; i--) {
        int ip = ipiv[i] - 1;
        if (ip != i) {
            for (int j = 0; j < nn; j++) {
                float _Complex tmp = a[i + j*lda_val];
                a[i + j*lda_val] = a[ip + j*lda_val];
                a[ip + j*lda_val] = tmp;
            }
        }
    }
}

FBR_EXPORT void cgetri(int *n, float _Complex *a, int *lda,
    const int *ipiv, float _Complex *work, int *lwork, int *info) {
    cgetri_(n, a, lda, ipiv, work, lwork, info);
}
