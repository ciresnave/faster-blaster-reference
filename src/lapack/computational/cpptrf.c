#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* CPPTRF_ - Cholesky factorization of float complex Hermitian positive-definite packed matrix */
LAPACK_KERNEL FBR_EXPORT void cpptrf_(const char *uplo, const int *n, float _Complex *ap, int *info) {
    if (!n || !info) {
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
    if (n_val < 0) { *info = -2; return; }
    if (n_val == 0 || !ap)
        return;

    int is_lower = (*uplo == 'L' || *uplo == 'l');

    if (!is_lower) {
        /* Upper: A = U^H * U, AP[j*(j+1)/2 + i] stores U[i,j] for i<=j */
        for (int j = 0; j < n_val; j++) {
            int jj = j*(j+1)/2 + j;
            float ajj = __real__(ap[jj]); /* diagonal is real */
            for (int k = 0; k < j; k++) {
                float ur = __real__(ap[j*(j+1)/2 + k]), ui = __imag__(ap[j*(j+1)/2 + k]);
                ajj -= ur*ur + ui*ui;
            }
            if (ajj <= (float)0) { *info = j+1; return; }
            __real__(ap[jj]) = (float)sqrtf(ajj);
            __imag__(ap[jj]) = (float)0;
            float inv = (float)1 / __real__(ap[jj]);
            for (int i = j+1; i < n_val; i++) {
                float xjir = __real__(ap[i*(i+1)/2 + j]);
                float xjii = __imag__(ap[i*(i+1)/2 + j]);
                for (int k = 0; k < j; k++) {
                    float ukjr = __real__(ap[j*(j+1)/2 + k]), ukji = __imag__(ap[j*(j+1)/2 + k]);
                    float ukir = __real__(ap[i*(i+1)/2 + k]), ukii = __imag__(ap[i*(i+1)/2 + k]);
                    /* AP[i,j] -= conj(U[k,j]) * U[k,i] */
                    xjir -= ukjr*ukir + ukji*ukii;
                    xjii -= ukjr*ukii - ukji*ukir;
                }
                __real__(ap[i*(i+1)/2 + j]) = xjir * inv;
                __imag__(ap[i*(i+1)/2 + j]) = xjii * inv;
            }
        }
    } else {
        /* Lower: A = L * L^H, AP[j*(2n-j-1)/2 + (i-j)] = L[i,j] for i>=j */
        for (int j = 0; j < n_val; j++) {
            int jj = j*(2*n_val-j+1)/2;
            float ajj = __real__(ap[jj]);
            for (int k = 0; k < j; k++) {
                float lr = __real__(ap[k*(2*n_val-k+1)/2 + (j-k)]);
                float li = __imag__(ap[k*(2*n_val-k+1)/2 + (j-k)]);
                ajj -= lr*lr + li*li;
            }
            if (ajj <= (float)0) { *info = j+1; return; }
            __real__(ap[jj]) = (float)sqrtf(ajj);
            __imag__(ap[jj]) = (float)0;
            float inv = (float)1 / __real__(ap[jj]);
            for (int i = j+1; i < n_val; i++) {
                float xijr = __real__(ap[jj + (i-j)]);
                float xiji = __imag__(ap[jj + (i-j)]);
                for (int k = 0; k < j; k++) {
                    float likr = __real__(ap[k*(2*n_val-k+1)/2 + (i-k)]);
                    float liki = __imag__(ap[k*(2*n_val-k+1)/2 + (i-k)]);
                    float ljkr = __real__(ap[k*(2*n_val-k+1)/2 + (j-k)]);
                    float ljki = __imag__(ap[k*(2*n_val-k+1)/2 + (j-k)]);
                    /* L[i,j] -= L[i,k] * conj(L[j,k]) */
                    xijr -= likr*ljkr + liki*ljki;
                    xiji -= liki*ljkr - likr*ljki;
                }
                __real__(ap[jj + (i-j)]) = xijr * inv;
                __imag__(ap[jj + (i-j)]) = xiji * inv;
            }
        }
    }
}

