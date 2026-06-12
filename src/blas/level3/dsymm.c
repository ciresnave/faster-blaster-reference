/**
 * @file dsymm.c
 * @brief Reference implementation of DSYMM (Double precision symmetric matrix multiply)
 *
 * DSYMM: C := alpha*A*B + beta*C (double precision)
 */

#include <blas_reference.h>

static int symm_side_valid(char side) {
    return side == 'L' || side == 'l' || side == 'R' || side == 'r';
}

static int symm_uplo_valid(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static double symmetric_entry_d(const double *a, int lda, int upper, int row, int col) {
    if (row == col) {
        return a[row + (col * lda)];
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : a[col + (row * lda)];
    }

    return (row > col) ? a[row + (col * lda)] : a[col + (row * lda)];
}

/**
 * Double precision symmetric matrix multiply
 */
BLAS_L3_KERNEL
void dsymm_ref(char side, char uplo, int m, int n, double alpha,
               const double *A, int lda, const double *B, int ldb,
               double beta, double *C, int ldc) {
    int is_left;
    int upper;
    int do_multiply;

    if (!C || m <= 0 || n <= 0)
        return;
    if (!symm_side_valid(side) || !symm_uplo_valid(uplo) || ldc < m)
        return;
    if (alpha == 0.0 && beta == 1.0) return;

    is_left = (side == 'L' || side == 'l');
    upper = (uplo == 'U' || uplo == 'u');
    do_multiply = (alpha != 0.0);

    for (int j = 0; j < n; j++) {
        if (beta == 0.0) {
            for (int i = 0; i < m; i++) {
                C[i + j * ldc] = 0.0;
            }
        } else if (beta != 1.0) {
            for (int i = 0; i < m; i++) {
                C[i + j * ldc] *= beta;
            }
        }
    }

    if (!do_multiply)
        return;

    if (!A || !B || lda < (is_left ? m : n) || ldb < m)
        return;

    if (is_left) {
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                double sum = 0.0;
                for (int k = 0; k < m; k++) {
                    sum += symmetric_entry_d(A, lda, upper, i, k) * B[k + j * ldb];
                }
                C[i + j * ldc] += alpha * sum;
            }
        }
    } else {
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                double sum = 0.0;
                for (int k = 0; k < n; k++) {
                    sum += B[i + k * ldb] * symmetric_entry_d(A, lda, upper, k, j);
                }
                C[i + j * ldc] += alpha * sum;
            }
        }
    }
}

