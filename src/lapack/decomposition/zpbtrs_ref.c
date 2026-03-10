/* zpbtrs_ref - Hermitian positive definite banded solve, complex double precision.
 * Identical to cpbtrs_ref but for double complex.
 */
#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

LAPACK_KERNEL int zpbtrs_ref(char uplo, int n, int kd, int nrhs,
                              const double _Complex *AB, int ldab,
                              double _Complex *B, int ldb) {
    int i, j, k;

    if (n < 0) return -2;
    if (kd < 0) return -3;
    if (nrhs < 0) return -4;
    if (ldab < kd + 1) return -6;
    if (ldb < (n > 1 ? n : 1)) return -8;
    if (n == 0 || nrhs == 0) return 0;

    for (j = 0; j < nrhs; j++) {
        double _Complex *b = B + j * ldb;

        if (uplo == 'L' || uplo == 'l') {
            for (i = 0; i < n; i++) {
                int kstart = (i > kd) ? (i - kd) : 0;
                for (k = kstart; k < i; k++) {
                    b[i] -= AB[(i - k) + k * ldab] * b[k];
                }
                b[i] /= __real__(AB[0 + i * ldab]);
            }
            for (i = n - 1; i >= 0; i--) {
                int kend = (i + kd <= n - 1) ? (i + kd) : (n - 1);
                for (k = i + 1; k <= kend; k++) {
                    b[i] -= conj(AB[(k - i) + i * ldab]) * b[k];
                }
                b[i] /= __real__(AB[0 + i * ldab]);
            }
        } else {
            for (i = 0; i < n; i++) {
                int kstart = (i > kd) ? (i - kd) : 0;
                for (k = kstart; k < i; k++) {
                    b[i] -= conj(AB[kd + k - i + i * ldab]) * b[k];
                }
                b[i] /= __real__(AB[kd + i * ldab]);
            }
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
