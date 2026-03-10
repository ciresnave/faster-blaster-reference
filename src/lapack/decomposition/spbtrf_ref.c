/* spbtrf_ref - Cholesky factorization of a symmetric positive definite banded matrix (single precision)
 * Computes A = L * L^T (uplo='L') or A = U^T * U (uplo='U').
 *
 * uplo: 'U' = upper triangular AB storage, 'L' = lower triangular AB storage
 * n   : order of matrix A
 * kd  : number of super- (if uplo='U') or sub-diagonals (if uplo='L')
 * AB  : on input, upper/lower triangular part of A in banded storage (ldab >= kd+1)
 *       on output, Cholesky factor U or L
 * ldab: leading dimension of AB
 * returns: 0 if success, j+1 if leading minor of order j+1 is not positive definite
 *
 * Band storage convention (0-indexed):
 *   'L': AB[r + j*ldab] = A[j+r, j],  r = 0..kd  (diagonal at row 0)
 *   'U': AB[kd+i-j + j*ldab] = A[i,j], i = max(0,j-kd)..j  (diagonal at row kd)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL int spbtrf_ref(char uplo, int n, int kd, float *AB, int ldab) {
    int j, k, i;

    if (n < 0) return -2;
    if (kd < 0) return -3;
    if (ldab < kd + 1) return -5;
    if (n == 0) return 0;

    if (uplo == 'L' || uplo == 'l') {
        /* Left-looking banded Cholesky: A = L * L^T */
        for (j = 0; j < n; j++) {
            float ajj = AB[0 + j * ldab];
            int kstart = (j > kd) ? (j - kd) : 0;

            /* Subtract contributions from already-factored columns */
            for (k = kstart; k < j; k++) {
                float t = AB[(j - k) + k * ldab];  /* L[j, k] */
                ajj -= t * t;
            }

            if (ajj <= 0.0f) {
                AB[0 + j * ldab] = ajj;
                return j + 1;
            }
            ajj = sqrtf(ajj);
            AB[0 + j * ldab] = ajj;

            /* Compute sub-diagonal elements L[j+i, j] for i = 1..klen */
            int klen = (j + kd <= n - 1) ? kd : (n - 1 - j);
            for (i = 1; i <= klen; i++) {
                float aij = AB[i + j * ldab];
                int kstart2 = (j + i > kd) ? (j + i - kd) : 0;
                for (k = kstart2; k < j; k++) {
                    aij -= AB[(j + i - k) + k * ldab] * AB[(j - k) + k * ldab];
                }
                AB[i + j * ldab] = aij / ajj;
            }
        }
    } else {
        /* Right-looking banded Cholesky: A = U^T * U */
        /* 'U': AB[kd + i - j + j*ldab] = A[i,j], diagonal at AB[kd + j*ldab] */
        for (j = 0; j < n; j++) {
            float ajj = AB[kd + j * ldab];
            int klen = (j + kd <= n - 1) ? kd : (n - 1 - j);

            if (ajj <= 0.0f) {
                AB[kd + j * ldab] = ajj;
                return j + 1;
            }
            ajj = sqrtf(ajj);
            AB[kd + j * ldab] = ajj;

            /* Divide super-diagonal elements U[j, j+i] by U[j,j] */
            for (i = 1; i <= klen; i++) {
                AB[kd - i + (j + i) * ldab] /= ajj;
            }

            /* Rank-1 update of trailing principal sub-block */
            for (k = 1; k <= klen; k++) {
                float ukj = AB[kd - k + (j + k) * ldab];  /* U[j, j+k] */
                for (int l = k; l <= klen; l++) {
                    AB[kd + k - l + (j + l) * ldab] -= ukj * AB[kd - l + (j + l) * ldab];
                }
            }
        }
    }

    return 0;
}
