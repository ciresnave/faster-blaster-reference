/* cpbtrf_ref - Cholesky factorization of Hermitian positive definite banded matrix
 * (complex single precision)
 * A = L * L^H (uplo='L') or A = U^H * U (uplo='U')
 * Diagonal of A must be real (Hermitian property).
 */
#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"
#include <math.h>

LAPACK_KERNEL int cpbtrf_ref(char uplo, int n, int kd, float _Complex *AB, int ldab) {
    int j, k, i;

    if (n < 0) return -2;
    if (kd < 0) return -3;
    if (ldab < kd + 1) return -5;
    if (n == 0) return 0;

    if (uplo == 'L' || uplo == 'l') {
        /* 'L': AB[r + j*ldab] = A[j+r, j],  diagonal at row 0 (real) */
        for (j = 0; j < n; j++) {
            float ajj = __real__(AB[0 + j * ldab]);  /* diagonal is real */
            int kstart = (j > kd) ? (j - kd) : 0;

            for (k = kstart; k < j; k++) {
                float _Complex t = AB[(j - k) + k * ldab];  /* L[j, k] */
                ajj -= cabsf(t) * cabsf(t);  /* |L[j,k]|^2 */
            }

            if (ajj <= 0.0f) {
                __real__(AB[0 + j * ldab]) = ajj;
                return j + 1;
            }
            ajj = sqrtf(ajj);
            AB[0 + j * ldab] = __builtin_complex(ajj, 0.0f);  /* store real diagonal */

            int klen = (j + kd <= n - 1) ? kd : (n - 1 - j);
            for (i = 1; i <= klen; i++) {
                float _Complex aij = AB[i + j * ldab];
                int kstart2 = (j + i > kd) ? (j + i - kd) : 0;
                for (k = kstart2; k < j; k++) {
                    float _Complex lik = AB[(j + i - k) + k * ldab];  /* L[j+i, k] */
                    float _Complex ljk = AB[(j - k) + k * ldab];      /* L[j, k]   */
                    aij -= lik * conjf(ljk);
                }
                AB[i + j * ldab] = aij / __builtin_complex(ajj, 0.0f);
            }
        }
    } else {
        /* 'U': right-looking. AB[kd+i-j + j*ldab] = A[i,j], diagonal at AB[kd + j*ldab] */
        for (j = 0; j < n; j++) {
            float ajj = __real__(AB[kd + j * ldab]);  /* real diagonal */
            int klen = (j + kd <= n - 1) ? kd : (n - 1 - j);

            if (ajj <= 0.0f) {
                __real__(AB[kd + j * ldab]) = ajj;
                return j + 1;
            }
            ajj = sqrtf(ajj);
            AB[kd + j * ldab] = __builtin_complex(ajj, 0.0f);

            /* Divide: U[j, j+i] /= U[j,j] */
            for (i = 1; i <= klen; i++) {
                AB[kd - i + (j + i) * ldab] /= __builtin_complex(ajj, 0.0f);
            }

            /* Rank-1 Hermitian update: A[j+k, j+l] -= conj(U[j,j+k]) * U[j,j+l] */
            for (k = 1; k <= klen; k++) {
                float _Complex ukj = AB[kd - k + (j + k) * ldab];
                for (int l = k; l <= klen; l++) {
                    AB[kd + k - l + (j + l) * ldab] -= conjf(ukj) * AB[kd - l + (j + l) * ldab];
                }
            }
        }
    }

    return 0;
}
