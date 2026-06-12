#include <blas_reference.h>

/* DPPTRF_ - Cholesky factorization of double-precision symmetric positive-definite packed matrix */
/* Upper packed: AP[j*(j+1)/2 + i] = A[i,j] for i<=j */
/* Lower packed: AP[j*(2n-j-1)/2 + (i-j)] = A[i,j] for i>=j */
LAPACK_KERNEL FBR_EXPORT void dpptrf_(const char *uplo, const int *n, double *ap, int *info) {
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
            double ajj = ap[jj];
            for (int k = 0; k < j; k++) {
                double ukj = ap[j*(j+1)/2 + k];
                ajj -= ukj * ukj;
            }
            if (ajj <= (double)0) { *info = j+1; return; }
            ap[jj] = (double)sqrt(ajj);
            double inv = (double)1 / ap[jj];
            for (int i = j+1; i < n_val; i++) {
                double xji = ap[i*(i+1)/2 + j];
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
            double ajj = ap[jj];
            for (int k = 0; k < j; k++) {
                /* L[j,k] = AP[k*(2n-k+1)/2 + (j-k)] */
                double ljk = ap[k * (2 * n_val - k + 1) / 2 + (j - k)];
                ajj -= ljk * ljk;
            }
            if (ajj <= (double)0) { *info = j+1; return; }
            ap[jj] = (double)sqrt(ajj);
            double inv = (double)1 / ap[jj];
            for (int i = j+1; i < n_val; i++) {
                double xij = ap[jj + (i-j)];
                for (int k = 0; k < j; k++) {
                    double lik = ap[k * (2 * n_val - k + 1) / 2 + (i - k)];
                    double ljk = ap[k * (2 * n_val - k + 1) / 2 + (j - k)];
                    xij -= lik * ljk;
                }
                ap[jj + (i-j)] = xij * inv;
            }
        }
    }
}
