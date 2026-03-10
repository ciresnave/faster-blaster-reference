/* zpbtrf_ref - Cholesky factorization of Hermitian positive definite banded matrix
 * (complex double precision). Identical to cpbtrf_ref but for double complex.
 */
#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"
#include <math.h>

LAPACK_KERNEL int zpbtrf_ref(char uplo, int n, int kd, double _Complex *AB, int ldab) {
    int j, k, i;

    if (n < 0) return -2;
    if (kd < 0) return -3;
    if (ldab < kd + 1) return -5;
    if (n == 0) return 0;

    if (uplo == 'L' || uplo == 'l') {
        for (j = 0; j < n; j++) {
            double ajj = __real__(AB[0 + j * ldab]);
            int kstart = (j > kd) ? (j - kd) : 0;

            for (k = kstart; k < j; k++) {
                double _Complex t = AB[(j - k) + k * ldab];
                ajj -= cabs(t) * cabs(t);
            }

            if (ajj <= 0.0) {
                __real__(AB[0 + j * ldab]) = ajj;
                return j + 1;
            }
            ajj = sqrt(ajj);
            AB[0 + j * ldab] = __builtin_complex(ajj, 0.0);

            int klen = (j + kd <= n - 1) ? kd : (n - 1 - j);
            for (i = 1; i <= klen; i++) {
                double _Complex aij = AB[i + j * ldab];
                int kstart2 = (j + i > kd) ? (j + i - kd) : 0;
                for (k = kstart2; k < j; k++) {
                    double _Complex lik = AB[(j + i - k) + k * ldab];
                    double _Complex ljk = AB[(j - k) + k * ldab];
                    aij -= lik * conj(ljk);
                }
                AB[i + j * ldab] = aij / __builtin_complex(ajj, 0.0);
            }
        }
    } else {
        for (j = 0; j < n; j++) {
            double ajj = __real__(AB[kd + j * ldab]);
            int klen = (j + kd <= n - 1) ? kd : (n - 1 - j);

            if (ajj <= 0.0) {
                __real__(AB[kd + j * ldab]) = ajj;
                return j + 1;
            }
            ajj = sqrt(ajj);
            AB[kd + j * ldab] = __builtin_complex(ajj, 0.0);

            for (i = 1; i <= klen; i++) {
                AB[kd - i + (j + i) * ldab] /= __builtin_complex(ajj, 0.0);
            }

            for (k = 1; k <= klen; k++) {
                double _Complex ukj = AB[kd - k + (j + k) * ldab];
                for (int l = k; l <= klen; l++) {
                    AB[kd + k - l + (j + l) * ldab] -= conj(ukj) * AB[kd - l + (j + l) * ldab];
                }
            }
        }
    }

    return 0;
}
