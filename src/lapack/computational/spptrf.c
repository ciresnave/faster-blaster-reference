#include <blas_reference.h>

/* SPPTRF_ - Cholesky factorization of float-precision symmetric positive-definite packed matrix */
/* Upper packed: AP[j*(j+1)/2 + i] = A[i,j] for i<=j */
/* Lower packed: AP[j*(2n-j-1)/2 + (i-j)] = A[i,j] for i>=j */
LAPACK_KERNEL FBR_EXPORT void spptrf_(const char *uplo, const int *n, float *ap, int *info) {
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
        /* Upper: A = U^T * U, AP[j*(j+1)/2 + i] = U[i,j] for i<=j */
        for (int j = 0; j < n_val; j++) {
            int jj = j*(j+1)/2 + j;  /* diagonal index */
            float ajj = ap[jj];
            for (int k = 0; k < j; k++) {
                float ukj = ap[j*(j+1)/2 + k];
                ajj -= ukj * ukj;
            }
            if (ajj <= (float)0) { *info = j+1; return; }
            ap[jj] = (float)sqrtf(ajj);
            float inv = (float)1 / ap[jj];
            for (int i = j+1; i < n_val; i++) {
                float xji = ap[i*(i+1)/2 + j];
                for (int k = 0; k < j; k++) {
                    xji -= ap[j*(j+1)/2 + k] * ap[i*(i+1)/2 + k];
                }
                ap[i*(i+1)/2 + j] = xji * inv;
            }
        }
    } else {
        /* Lower: A = L * L^T, AP[j*(2n-j+1)/2 + (i-j)] = L[i,j] for i>=j */
        for (int j = 0; j < n_val; j++) {
            int jj = j * (2 * n_val - j + 1) / 2; /* start of column j in lower packed */
            float ajj = ap[jj];
            for (int k = 0; k < j; k++) {
                /* L[j,k] = AP[k*(2n-k+1)/2 + (j-k)] */
                float ljk = ap[k * (2 * n_val - k + 1) / 2 + (j - k)];
                ajj -= ljk * ljk;
            }
            if (ajj <= (float)0) { *info = j+1; return; }
            ap[jj] = (float)sqrtf(ajj);
            float inv = (float)1 / ap[jj];
            for (int i = j+1; i < n_val; i++) {
                float xij = ap[jj + (i-j)];
                for (int k = 0; k < j; k++) {
                    float lik = ap[k * (2 * n_val - k + 1) / 2 + (i - k)];
                    float ljk = ap[k * (2 * n_val - k + 1) / 2 + (j - k)];
                    xij -= lik * ljk;
                }
                ap[jj + (i-j)] = xij * inv;
            }
        }
    }
}
