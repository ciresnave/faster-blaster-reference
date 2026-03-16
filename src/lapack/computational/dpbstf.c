#include <blas_reference.h>
#include <math.h>
#include <string.h>

/*
 * DPBSTF - Split Cholesky factorization of a symmetric positive definite
 * band matrix A. Computes A = S^T * S or A = S * S^T.
 * Double precision real version of cpbstf_.
 */
LAPACK_KERNEL FBR_EXPORT void dpbstf_(char *uplo, int *n, int *kd,
                                       double *ab, int *ldab, int *info) {
    *info = 0;
    const int nv = *n;
    const int kdv = *kd;
    const int ldabv = *ldab;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');

    if (nv <= 0) { return; }

    if (upper) {
        /* Upper: ab[kd + i - j][j] = A[i,j], 0 <= j-i <= kd */
        for (int j = 0; j < nv; j++) {
            /* Process diagonal element */
            double ajj = ab[(size_t)kdv * (size_t)ldabv + (size_t)j];
            if (ajj <= 0.0) { *info = j + 1; return; }
            /* Update diagonal */
            int kstart = (j - kdv > 0) ? j - kdv : 0;
            double sum = 0.0;
            for (int k = kstart; k < j; k++) {
                double akj = ab[(size_t)(kdv + k - j) * (size_t)ldabv + (size_t)j];
                sum += akj * akj;
            }
            ajj -= sum;
            if (ajj <= 0.0) { *info = j + 1; return; }
            ab[(size_t)kdv * (size_t)ldabv + (size_t)j] = sqrt(ajj);
            double inv_ajj = 1.0 / sqrt(ajj);

            /* Update super-diagonal elements */
            int jend = j + kdv < nv ? j + kdv : nv - 1;
            for (int i = j + 1; i <= jend; i++) {
                double aij = ab[(size_t)(kdv + j - i) * (size_t)ldabv + (size_t)i];
                int lstart = (j - kdv > 0) ? j - kdv : 0;
                double dot = 0.0;
                for (int k = lstart; k < j; k++) {
                    int row_k = kdv + k - j;
                    int row_ki = kdv + k - i;
                    if (row_k >= 0 && row_ki >= 0) {
                        dot += ab[(size_t)row_k * (size_t)ldabv + (size_t)j] *
                               ab[(size_t)row_ki * (size_t)ldabv + (size_t)i];
                    }
                }
                ab[(size_t)(kdv + j - i) * (size_t)ldabv + (size_t)i] = (aij - dot) * inv_ajj;
            }
        }
    } else {
        /* Lower: ab[i-j][j] = A[i,j], 0 <= i-j <= kd */
        for (int j = 0; j < nv; j++) {
            double ajj = ab[0 * (size_t)ldabv + (size_t)j];
            if (ajj <= 0.0) { *info = j + 1; return; }
            int kstart = (j - kdv > 0) ? j - kdv : 0;
            double sum = 0.0;
            for (int k = kstart; k < j; k++) {
                double akj = ab[(size_t)(j - k) * (size_t)ldabv + (size_t)k];
                sum += akj * akj;
            }
            ajj -= sum;
            if (ajj <= 0.0) { *info = j + 1; return; }
            ab[0 * (size_t)ldabv + (size_t)j] = sqrt(ajj);
        }
    }
    (void)kdv;
}
