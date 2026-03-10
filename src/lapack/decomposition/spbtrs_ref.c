/* spbtrs_ref - Solve symmetric positive definite banded system using Cholesky factors
 * (single precision). Solves A * X = B where A was factored by spbtrf_ref.
 *
 * uplo: 'U' stored as U^T*U, 'L' stored as L*L^T
 * n   : order of A
 * kd  : half-bandwidth
 * nrhs: number of right-hand sides
 * AB  : banded Cholesky factors from spbtrf_ref
 * ldab: leading dimension of AB
 * B   : on input RHS, on output solution X (n x nrhs column-major)
 * ldb : leading dimension of B
 * returns: 0 = success, <0 = argument error
 */
#include <blas_reference.h>

LAPACK_KERNEL int spbtrs_ref(char uplo, int n, int kd, int nrhs,
                              const float *AB, int ldab, float *B, int ldb) {
    int i, j, k;

    if (n < 0) return -2;
    if (kd < 0) return -3;
    if (nrhs < 0) return -4;
    if (ldab < kd + 1) return -6;
    if (ldb < (n > 1 ? n : 1)) return -8;
    if (n == 0 || nrhs == 0) return 0;

    for (j = 0; j < nrhs; j++) {
        float *b = B + j * ldb;

        if (uplo == 'L' || uplo == 'l') {
            /* Forward: solve L * y = b */
            for (i = 0; i < n; i++) {
                int kstart = (i > kd) ? (i - kd) : 0;
                for (k = kstart; k < i; k++) {
                    b[i] -= AB[(i - k) + k * ldab] * b[k];
                }
                b[i] /= AB[0 + i * ldab];
            }
            /* Backward: solve L^T * x = y */
            for (i = n - 1; i >= 0; i--) {
                int kend = (i + kd <= n - 1) ? (i + kd) : (n - 1);
                for (k = i + 1; k <= kend; k++) {
                    b[i] -= AB[(k - i) + i * ldab] * b[k];
                }
                b[i] /= AB[0 + i * ldab];
            }
        } else {
            /* 'U': diagonal at AB[kd + j*ldab], U[i,j] = AB[kd+i-j + j*ldab] */
            /* Forward: solve U^T * y = b */
            for (i = 0; i < n; i++) {
                int kstart = (i > kd) ? (i - kd) : 0;
                for (k = kstart; k < i; k++) {
                    /* U^T[i,k] = U[k,i] = AB[kd + k - i + i*ldab] */
                    b[i] -= AB[kd + k - i + i * ldab] * b[k];
                }
                b[i] /= AB[kd + i * ldab];
            }
            /* Backward: solve U * x = y */
            for (i = n - 1; i >= 0; i--) {
                int kend = (i + kd <= n - 1) ? (i + kd) : (n - 1);
                for (k = i + 1; k <= kend; k++) {
                    /* U[i,k] = AB[kd + i - k + k*ldab] */
                    b[i] -= AB[kd + i - k + k * ldab] * b[k];
                }
                b[i] /= AB[kd + i * ldab];
            }
        }
    }

    return 0;
}
