#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* CPOTRS - Solve Hermitian positive-definite system using CPOTRF factorization */
LAPACK_KERNEL FBR_EXPORT void cpotrs_(const char *uplo, const int *n, const int *nrhs,
    const float _Complex *A, const int *lda, float _Complex *B, const int *ldb, int *info) {
    if (!n || !nrhs || !lda || !ldb || !info) {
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
    int nrhs_val = *nrhs;
    int lda_val = *lda;
    int ldb_val = *ldb;
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (nrhs_val < 0) {
        *info = -3;
        return;
    }
    if (lda_val < ((n_val > 1) ? n_val : 1)) {
        *info = -5;
        return;
    }
    if (ldb_val < ((n_val > 1) ? n_val : 1)) {
        *info = -7;
        return;
    }
    if (n_val == 0 || nrhs_val == 0 || !A || !B) {
        return;
    }

    int is_lower = (*uplo == 'L' || *uplo == 'l');

    if (is_lower) {
        /* Solve L*Y = B */
        for (int j = 0; j < nrhs_val; j++) {
            float _Complex *bj = &B[j*ldb_val];
            for (int i = 0; i < n_val; i++) {
                float xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = 0; k < i; k++) {
                    float lr = __real__(A[i + k*lda_val]), li = __imag__(A[i + k*lda_val]);
                    float br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= lr*br - li*bi;
                    xi -= lr*bi + li*br;
                }
                /* Divide by real diagonal L[i,i] */
                float lii = __real__(A[i + i*lda_val]);
                __real__(bj[i]) = xr / lii;
                __imag__(bj[i]) = xi / lii;
            }
        }
        /* Solve L^H*X = Y */
        for (int j = 0; j < nrhs_val; j++) {
            float _Complex *bj = &B[j*ldb_val];
            for (int i = n_val-1; i >= 0; i--) {
                float xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = i+1; k < n_val; k++) {
                    /* conj(L[k,i]) = (L[k,i].re, -L[k,i].im) */
                    float lr =  __real__(A[k + i*lda_val]);
                    float li = -__imag__(A[k + i*lda_val]);
                    float br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= lr*br - li*bi;
                    xi -= lr*bi + li*br;
                }
                float lii = __real__(A[i + i*lda_val]);
                __real__(bj[i]) = xr / lii;
                __imag__(bj[i]) = xi / lii;
            }
        }
    } else {
        /* Solve U^H*Y = B */
        for (int j = 0; j < nrhs_val; j++) {
            float _Complex *bj = &B[j*ldb_val];
            for (int i = 0; i < n_val; i++) {
                float xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = 0; k < i; k++) {
                    /* conj(U[k,i]) */
                    float ur =  __real__(A[k + i*lda_val]);
                    float ui = -__imag__(A[k + i*lda_val]);
                    float br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= ur*br - ui*bi;
                    xi -= ur*bi + ui*br;
                }
                float uii = __real__(A[i + i*lda_val]);
                __real__(bj[i]) = xr / uii;
                __imag__(bj[i]) = xi / uii;
            }
        }
        /* Solve U*X = Y */
        for (int j = 0; j < nrhs_val; j++) {
            float _Complex *bj = &B[j*ldb_val];
            for (int i = n_val-1; i >= 0; i--) {
                float xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = i+1; k < n_val; k++) {
                    float ur = __real__(A[i + k*lda_val]), ui = __imag__(A[i + k*lda_val]);
                    float br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= ur*br - ui*bi;
                    xi -= ur*bi + ui*br;
                }
                float uii = __real__(A[i + i*lda_val]);
                __real__(bj[i]) = xr / uii;
                __imag__(bj[i]) = xi / uii;
            }
        }
    }
}
