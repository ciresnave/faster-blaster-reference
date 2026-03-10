/* dpbtrs_ref - Symmetric positive definite banded solve, double precision. */
#include <blas_reference.h>

LAPACK_KERNEL int dpbtrs_ref(char uplo, int n, int kd, int nrhs,
                              const double *AB, int ldab, double *B, int ldb) {
    int i, j, k;

    if (n < 0) return -2;
    if (kd < 0) return -3;
    if (nrhs < 0) return -4;
    if (ldab < kd + 1) return -6;
    if (ldb < (n > 1 ? n : 1)) return -8;
    if (n == 0 || nrhs == 0) return 0;

    for (j = 0; j < nrhs; j++) {
        double *b = B + j * ldb;

        if (uplo == 'L' || uplo == 'l') {
            for (i = 0; i < n; i++) {
                int kstart = (i > kd) ? (i - kd) : 0;
                for (k = kstart; k < i; k++) {
                    b[i] -= AB[(i - k) + k * ldab] * b[k];
                }
                b[i] /= AB[0 + i * ldab];
            }
            for (i = n - 1; i >= 0; i--) {
                int kend = (i + kd <= n - 1) ? (i + kd) : (n - 1);
                for (k = i + 1; k <= kend; k++) {
                    b[i] -= AB[(k - i) + i * ldab] * b[k];
                }
                b[i] /= AB[0 + i * ldab];
            }
        } else {
            for (i = 0; i < n; i++) {
                int kstart = (i > kd) ? (i - kd) : 0;
                for (k = kstart; k < i; k++) {
                    b[i] -= AB[kd + k - i + i * ldab] * b[k];
                }
                b[i] /= AB[kd + i * ldab];
            }
            for (i = n - 1; i >= 0; i--) {
                int kend = (i + kd <= n - 1) ? (i + kd) : (n - 1);
                for (k = i + 1; k <= kend; k++) {
                    b[i] -= AB[kd + i - k + k * ldab] * b[k];
                }
                b[i] /= AB[kd + i * ldab];
            }
        }
    }

    return 0;
}
