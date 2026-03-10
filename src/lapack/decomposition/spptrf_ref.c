/* SPPTRF - Single-precision packed symmetric positive definite Cholesky factorization.
 *
 * Computes the Cholesky factorization A = L*L^T (uplo='L') or A = U^T*U (uplo='U')
 * where A is stored in packed triangular format.
 *
 * Packed lower storage:  AP[j*n - j*(j-1)/2 + (i-j)] = A[i,j]  for 0 <= j <= i < n
 * Packed upper storage:  AP[j*(j+1)/2 + i]            = A[i,j]  for 0 <= i <= j < n
 */
#include <blas_reference.h>
#include <math.h>

/* Lower-packed index: AP[LP(j,i)] = A[i,j] for i >= j (0-indexed) */
#define LP(n_,j_,i_) ((j_)*(n_) - (j_)*((j_)-1)/2 + ((i_)-(j_)))
/* Upper-packed index: AP[UP(j,i)] = A[i,j] for i <= j (0-indexed) */
#define UP(j_,i_)    ((j_)*((j_)+1)/2 + (i_))

LAPACK_KERNEL int spptrf_ref(char uplo, int n, float *ap) {
    int j, i, k;
    float ajj;

    if (n < 0) return -2;
    if (ap == NULL && n > 0) return -3;

    if (uplo == 'L' || uplo == 'l') {
        /* Left-looking column-by-column Cholesky for lower packed storage */
        for (j = 0; j < n; j++) {
            ajj = ap[LP(n, j, j)];
            /* Subtract squared contributions from previous columns */
            for (k = 0; k < j; k++) {
                float ljk = ap[LP(n, k, j)]; /* L[j,k] */
                ajj -= ljk * ljk;
            }
            if (ajj <= 0.0f) return j + 1; /* not positive definite */
            ajj = sqrtf(ajj);
            ap[LP(n, j, j)] = ajj;
            /* Update sub-column elements L[i,j] for i > j */
            for (i = j + 1; i < n; i++) {
                float aij = ap[LP(n, j, i)];
                for (k = 0; k < j; k++) {
                    aij -= ap[LP(n, k, i)] * ap[LP(n, k, j)]; /* L[i,k]*L[j,k] */
                }
                ap[LP(n, j, i)] = aij / ajj;
            }
        }
    } else { /* 'U' */
        /* Right-looking column-by-column Cholesky for upper packed storage */
        for (j = 0; j < n; j++) {
            ajj = ap[UP(j, j)];
            /* Subtract squared contributions from previous rows k < j */
            for (k = 0; k < j; k++) {
                float ukj = ap[UP(j, k)]; /* U[k,j] */
                ajj -= ukj * ukj;
            }
            if (ajj <= 0.0f) return j + 1;
            ajj = sqrtf(ajj);
            ap[UP(j, j)] = ajj;
            /* Update elements U[j,i] for i > j (stored as AP[UP(i,j)]) */
            for (i = j + 1; i < n; i++) {
                float aij = ap[UP(i, j)]; /* U[j,i] */
                for (k = 0; k < j; k++) {
                    aij -= ap[UP(j, k)] * ap[UP(i, k)]; /* U[k,j]*U[k,i] */
                }
                ap[UP(i, j)] = aij / ajj;
            }
        }
    }
    return 0;
}


#undef LP
#undef UP
