#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* CPOTRF - Cholesky factorization of complex Hermitian positive-definite matrix */
LAPACK_KERNEL FBR_EXPORT void cpotrf_(const char *uplo, const int *n, float _Complex *A,
    const int *lda, int *info) {
    if (!n || !lda || !info) {
        if (info) {
            *info = 0;
        }
        return;
    }

    *info = 0;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }

    int n_val = *n;
    int lda_val = *lda;
    if (n_val < 0) { *info = -2; return; }
    if (lda_val < ((n_val > 1) ? n_val : 1)) {
        *info = -4;
        return;
    }
    if (n_val == 0 || !A)
        return;

    int is_lower = (*uplo == 'L' || *uplo == 'l');

    if (is_lower) {
        /* A = L * L^H  (lower triangular) */
        for (int j = 0; j < n_val; j++) {
            /* ajj = real part of A[j,j] - sum_{k<j} |L[j,k]|^2 */
            float ajj = __real__(A[j + j*lda_val]);
            for (int k = 0; k < j; k++) {
                float lr = __real__(A[j + k*lda_val]), li = __imag__(A[j + k*lda_val]);
                ajj -= lr*lr + li*li;
            }
            if (ajj <= 0.0f) { *info = j+1; return; }
            ajj = sqrtf(ajj);
            __real__(A[j + j*lda_val]) = ajj;
            __imag__(A[j + j*lda_val]) = 0.0f;

            float inv_ajj = 1.0f / ajj;
            for (int i = j+1; i < n_val; i++) {
                /* A[i,j] -= sum_{k<j} L[i,k] * conj(L[j,k]) */
                float ar = __real__(A[i + j*lda_val]), ai = __imag__(A[i + j*lda_val]);
                for (int k = 0; k < j; k++) {
                    /* L[i,k] * conj(L[j,k]) */
                    float ikr = __real__(A[i + k*lda_val]), iki = __imag__(A[i + k*lda_val]);
                    float jkr = __real__(A[j + k*lda_val]), jki = __imag__(A[j + k*lda_val]);
                    ar -= ikr*jkr + iki*jki; /* real part of ik*conj(jk) */
                    ai -= iki*jkr - ikr*jki; /* imag part of ik*conj(jk) */
                }
                __real__(A[i + j*lda_val]) = ar * inv_ajj;
                __imag__(A[i + j*lda_val]) = ai * inv_ajj;
            }
        }
    } else {
        /* A = U^H * U  (upper triangular) */
        for (int j = 0; j < n_val; j++) {
            float ajj = __real__(A[j + j*lda_val]);
            for (int k = 0; k < j; k++) {
                float ur = __real__(A[k + j*lda_val]), ui = __imag__(A[k + j*lda_val]);
                ajj -= ur*ur + ui*ui;
            }
            if (ajj <= 0.0f) { *info = j+1; return; }
            ajj = sqrtf(ajj);
            __real__(A[j + j*lda_val]) = ajj;
            __imag__(A[j + j*lda_val]) = 0.0f;

            float inv_ajj = 1.0f / ajj;
            for (int i = j+1; i < n_val; i++) {
                float ar = __real__(A[j + i*lda_val]), ai = __imag__(A[j + i*lda_val]);
                for (int k = 0; k < j; k++) {
                    float kjr = __real__(A[k + j*lda_val]), kji = __imag__(A[k + j*lda_val]);
                    float kir = __real__(A[k + i*lda_val]), kii = __imag__(A[k + i*lda_val]);
                    /* conj(U[k,j]) * U[k,i] */
                    ar -= kjr*kir + kji*kii;
                    ai -= kjr*kii - kji*kir;
                }
                __real__(A[j + i*lda_val]) = ar * inv_ajj;
                __imag__(A[j + i*lda_val]) = ai * inv_ajj;
            }
        }
    }
}
