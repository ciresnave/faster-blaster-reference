/* SPPTRS - Single-precision packed symmetric positive definite Cholesky solve.
 * Solves A*X = B using the Cholesky factors from SPPTRF.
 * A = L*L^T ('L') or A = U^T*U ('U'), packed triangular storage.
 */
#include <blas_reference.h>

#define LP(n_,j_,i_) ((j_)*(n_) - (j_)*((j_)-1)/2 + ((i_)-(j_)))
#define UP(j_,i_)    ((j_)*((j_)+1)/2 + (i_))

LAPACK_KERNEL int spptrs_ref(char uplo, int n, int nrhs, const float *ap, float *b, int ldb) {
    int j, i, k, rhs;
    if (n < 0) return -2;
    if (nrhs < 0) return -3;

    if (uplo == 'L' || uplo == 'l') {
        /* Solve L * L^T * X = B */
        for (rhs = 0; rhs < nrhs; rhs++) {
            float *x = b + rhs * ldb;
            /* Forward: L * Y = B  ->  Y[j] = (B[j] - sum_{k<j} L[j,k]*Y[k]) / L[j,j] */
            for (j = 0; j < n; j++) {
                float sum = x[j];
                for (k = 0; k < j; k++) {
                    sum -= ap[LP(n, k, j)] * x[k]; /* L[j,k] */
                }
                x[j] = sum / ap[LP(n, j, j)];
            }
            /* Backward: L^T * X = Y  ->  X[j] = (Y[j] - sum_{i>j} L[i,j]*X[i]) / L[j,j] */
            for (j = n - 1; j >= 0; j--) {
                float sum = x[j];
                for (i = j + 1; i < n; i++) {
                    sum -= ap[LP(n, j, i)] * x[i]; /* L[i,j] = AP[LP(n,j,i)] */
                }
                x[j] = sum / ap[LP(n, j, j)];
            }
        }
    } else { /* 'U': Solve U^T * U * X = B */
        for (rhs = 0; rhs < nrhs; rhs++) {
            float *x = b + rhs * ldb;
            /* Forward: U^T * Y = B  ->  Y[j] = (B[j] - sum_{k<j} U[k,j]*Y[k]) / U[j,j] */
            for (j = 0; j < n; j++) {
                float sum = x[j];
                for (k = 0; k < j; k++) {
                    sum -= ap[UP(j, k)] * x[k]; /* U[k,j] = AP[UP(j,k)] */
                }
                x[j] = sum / ap[UP(j, j)];
            }
            /* Backward: U * X = Y  ->  X[j] = (Y[j] - sum_{i>j} U[j,i]*X[i]) / U[j,j] */
            for (j = n - 1; j >= 0; j--) {
                float sum = x[j];
                for (i = j + 1; i < n; i++) {
                    sum -= ap[UP(i, j)] * x[i]; /* U[j,i] = AP[UP(i,j)] */
                }
                x[j] = sum / ap[UP(j, j)];
            }
        }
    }
    return 0;
}

#undef LP
#undef UP
