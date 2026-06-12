/**
 * @file sgetrf.c
 * @brief Reference implementation of SGETRF (Single precision LU factorization)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void sgetrf_(int *m, int *n, float *A, int *lda,
    int *ipiv, int *info) {
    int mm;
    int nn;
    int lda_v;

    if (!m || !n || !lda || !info) {
        return;
    }

    mm = *m;
    nn = *n;
    lda_v = *lda;
    *info = 0;
    if (mm < 0) {
        *info = -1;
        return;
    }
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (lda_v < ((mm > 0) ? mm : 1)) {
        *info = -4;
        return;
    }
    if (mm <= 0 || nn <= 0) return;
    if (!A || !ipiv) {
        return;
    }

    int minmn = mm < nn ? mm : nn;
    for (int k = 0; k < minmn; k++) {
        /* Find pivot */
        int ipiv_k = k;
        float pivot = fabsf(A[k + k * lda_v]);
        for (int i = k + 1; i < mm; i++) {
            float av = fabsf(A[i + k * lda_v]);
            if (av > pivot) { ipiv_k = i; pivot = av; }
        }
        ipiv[k] = ipiv_k + 1;
        if (pivot == 0.0f) { if (*info == 0) *info = k + 1; continue; }
        /* Swap rows */
        if (ipiv_k != k) {
            for (int j = 0; j < nn; j++) {
                float tmp = A[k + j * lda_v];
                A[k + j * lda_v] = A[ipiv_k + j * lda_v];
                A[ipiv_k + j * lda_v] = tmp;
            }
        }
        /* Scale column */
        float inv = 1.0f / A[k + k * lda_v];
        for (int i = k + 1; i < mm; i++) A[i + k * lda_v] *= inv;
        /* Update trailing submatrix */
        for (int j = k + 1; j < nn; j++) {
            float akj = A[k + j * lda_v];
            for (int i = k + 1; i < mm; i++) A[i + j * lda_v] -= A[i + k * lda_v] * akj;
        }
    }
}
