/**
 * @file dtrmm.c
 * @brief Reference implementation of DTRMM (Double precision triangular matrix multiply)
 *
 * DTRMM: B := alpha*A*B (double precision)
 */

#include <blas_reference.h>

/**
 * Double precision triangular matrix multiply
 */
BLAS_L3_KERNEL
void dtrmm_ref(char side, char uplo, char trans, char diag, int m, int n, double alpha,
               const double *A, int lda, double *B, int ldb) {
    
    if (m <= 0 || n <= 0) return;
    if (alpha == 0.0) {
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                B[i + j * ldb] = 0.0;
            }
        }
        return;
    }
    
    int is_left = (side == 'L' || side == 'l');
    int is_lower = (uplo == 'L' || uplo == 'l');
    int is_unit = (diag == 'U' || diag == 'u');
    int is_notrans = (trans == 'N' || trans == 'n');
    
    if (is_left) {
        if (is_notrans) {
            /* B := alpha * op(A) * B where op(A) = A (no transpose)
             * Upper tri: process TOP to BOTTOM; Lower tri: process BOTTOM to TOP */
            for (int j = 0; j < n; j++) {
                if (!is_lower) {
                    /* Upper triangular: B_new[i,j] = alpha * (A[i,i]*B[i,j] + sum_{k>i} A[i,k]*B[k,j]) */
                    for (int i = 0; i < m; i++) {
                        double temp = is_unit ? B[i + j * ldb] : A[i + i * lda] * B[i + j * ldb];
                        for (int k = i + 1; k < m; k++) {
                            temp += A[i + k * lda] * B[k + j * ldb];
                        }
                        B[i + j * ldb] = alpha * temp;
                    }
                } else {
                    /* Lower triangular: B_new[i,j] = alpha * (sum_{k<i} A[i,k]*B[k,j] + A[i,i]*B[i,j]) */
                    for (int i = m - 1; i >= 0; i--) {
                        double temp = is_unit ? B[i + j * ldb] : A[i + i * lda] * B[i + j * ldb];
                        for (int k = 0; k < i; k++) {
                            temp += A[i + k * lda] * B[k + j * ldb];
                        }
                        B[i + j * ldb] = alpha * temp;
                    }
                }
            }
        }
    } else {
        for (int j = 0; j < n; j++) {
            if (alpha != 1.0) {
                for (int i = 0; i < m; i++) {
                    B[i + j * ldb] *= alpha;
                }
            }
            
            if (is_lower) {
                for (int k = 0; k < j; k++) {
                    double akj = A[k + j * lda];
                    if (akj != 0.0) {
                        for (int i = 0; i < m; i++) {
                            B[i + j * ldb] += akj * B[i + k * ldb];
                        }
                    }
                }
            } else {
                for (int k = j + 1; k < n; k++) {
                    double akj = A[k + j * lda];
                    if (akj != 0.0) {
                        for (int i = 0; i < m; i++) {
                            B[i + j * ldb] += akj * B[i + k * ldb];
                        }
                    }
                }
            }
        }
    }
}

