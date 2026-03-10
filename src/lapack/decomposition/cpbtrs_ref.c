/* cpbtrs_ref - Hermitian positive definite banded solve, complex single precision.
 * Solves A * X = B where A = L*L^H (uplo='L') or A = U^H*U (uplo='U').
 */
#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

LAPACK_KERNEL int cpbtrs_ref(char uplo, int n, int kd, int nrhs,
                              const float _Complex *AB, int ldab,
                              float _Complex *B, int ldb) {
    int i, j, k;

    if (n < 0) return -2;
    if (kd < 0) return -3;
    if (nrhs < 0) return -4;
    if (ldab < kd + 1) return -6;
    if (ldb < (n > 1 ? n : 1)) return -8;
    if (n == 0 || nrhs == 0) return 0;

    for (j = 0; j < nrhs; j++) {
        float _Complex *b = B + j * ldb;

        if (uplo == 'L' || uplo == 'l') {
            /* Forward: solve L * y = b */
            for (i = 0; i < n; i++) {
                int kstart = (i > kd) ? (i - kd) : 0;
                for (k = kstart; k < i; k++) {
                    b[i] -= AB[(i - k) + k * ldab] * b[k];
                }
                /* L[i,i] is real (Hermitian diagonal) */
                b[i] /= __real__(AB[0 + i * ldab]);
            }
            /* Backward: solve L^H * x = y */
            for (i = n - 1; i >= 0; i--) {
                int kend = (i + kd <= n - 1) ? (i + kd) : (n - 1);
                for (k = i + 1; k <= kend; k++) {
                    b[i] -= conjf(AB[(k - i) + i * ldab]) * b[k];
                }
                b[i] /= __real__(AB[0 + i * ldab]);
            }
        } else {
            /* Forward: solve U^H * y = b */
            for (i = 0; i < n; i++) {
                int kstart = (i > kd) ? (i - kd) : 0;
                for (k = kstart; k < i; k++) {
                    /* (U^H)[i,k] = conj(U[k,i]) = conj(AB[kd+k-i + i*ldab]) */
                    b[i] -= conjf(AB[kd + k - i + i * ldab]) * b[k];
                }
                /* U[i,i] diagonal is real */
                b[i] /= __real__(AB[kd + i * ldab]);
            }
            /* Backward: solve U * x = y */
            for (i = n - 1; i >= 0; i--) {
                int kend = (i + kd <= n - 1) ? (i + kd) : (n - 1);
                for (k = i + 1; k <= kend; k++) {
                    b[i] -= AB[kd + i - k + k * ldab] * b[k];
                }
                b[i] /= __real__(AB[kd + i * ldab]);
            }
        }
    }

    return 0;
}
