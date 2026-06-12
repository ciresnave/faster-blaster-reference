/**
 * @file dsyrk.c
 * @brief Reference implementation of DSYRK (Double precision symmetric rank-k update)
 */

#include <blas_reference.h>

static int syrk_real_trans_valid(char trans) {
    return trans == 'N' || trans == 'n' || trans == 'T' || trans == 't' || trans == 'C' || trans == 'c';
}

static int syrk_uplo_valid(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

void dsyrk_ref(char uplo, char trans, int n, int k, double alpha,
               const double *A, int lda, double beta, double *C, int ldc) {

    if (n <= 0 || !C)
        return;
    if (!syrk_uplo_valid(uplo) || !syrk_real_trans_valid(trans) || ldc < n)
        return;
    int is_lower = (uplo == 'L' || uplo == 'l');
    int is_trans = (trans == 'T' || trans == 't' || trans == 'C' || trans == 'c');
    if (k <= 0) {
        for (int j = 0; j < n; j++) {
            int start = is_lower ? j : 0;
            int end = is_lower ? n : j + 1;
            for (int i = start; i < end; i++) {
                C[i + j * ldc] *= beta;
            }
        }
        return;
    }

    if (!A || lda < (is_trans ? k : n))
        return;

    for (int j = 0; j < n; j++) {
        int start = is_lower ? j : 0;
        int end = is_lower ? n : j + 1;
        for (int i = start; i < end; i++) {
            C[i + j * ldc] *= beta;
        }
    }
    
    if (is_trans) {
        /* C := alpha*A^T*A + beta*C: C[i,j] = sum_l A[l,i]*A[l,j] */
        for (int i = 0; i < n; i++) {
            for (int j = (is_lower ? 0 : i); j < (is_lower ? i + 1 : n); j++) {
                double sum = 0.0;
                for (int l = 0; l < k; l++) {
                    sum += A[l + i * lda] * A[l + j * lda]; /* A^T col-major */
                }
                C[i + j * ldc] += alpha * sum;
            }
        }
    } else {
        /* C := alpha*A*A^T + beta*C: C[i,j] = sum_l A[i,l]*A[j,l] */
        for (int i = 0; i < n; i++) {
            for (int j = (is_lower ? 0 : i); j < (is_lower ? i + 1 : n); j++) {
                double sum = 0.0;
                for (int l = 0; l < k; l++) {
                    sum += A[i + l * lda] * A[j + l * lda]; /* A col-major */
                }
                C[i + j * ldc] += alpha * sum;
            }
        }
    }
}
