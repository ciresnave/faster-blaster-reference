/**
 * @file ssyr2k.c
 * @brief Reference implementation of SSYR2K (Symmetric rank-2k update)
 *
 * SSYR2K: C := alpha*A*B^T + alpha*B*A^T + beta*C where C is symmetric
 */

#include <blas_reference.h>

static int syr2k_real_trans_valid(char trans) {
    return trans == 'N' || trans == 'n' || trans == 'T' || trans == 't' || trans == 'C' || trans == 'c';
}

static int syr2k_uplo_valid(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

void ssyr2k_ref(char uplo, char trans, int n, int k, float alpha,
                const float *A, int lda, const float *B, int ldb,
                float beta, float *C, int ldc) {
    int is_lower;
    int is_trans;
    int do_multiply;

    if (!C || n <= 0)
        return;
    if (!syr2k_uplo_valid(uplo) || !syr2k_real_trans_valid(trans) || ldc < n)
        return;

    is_lower = (uplo == 'L' || uplo == 'l');
    is_trans = (trans == 'T' || trans == 't' || trans == 'C' || trans == 'c');
    do_multiply = (alpha != 0.0F && k > 0);

    if (!do_multiply) {
        for (int j = 0; j < n; j++) {
            int start = is_lower ? j : 0;
            int end = is_lower ? n : j + 1;
            for (int i = start; i < end; i++) {
                C[i + j * ldc] *= beta;
            }
        }
        return;
    }

    if (!A || !B || lda < (is_trans ? k : n) || ldb < (is_trans ? k : n))
        return;

    /* Beta scaling of C */
    for (int j = 0; j < n; j++) {
        int start = is_lower ? j : 0;
        int end = is_lower ? n : j + 1;
        for (int i = start; i < end; i++) {
            C[i + j * ldc] *= beta;
        }
    }
    
    /* Alpha update */
    if (is_trans) {
        /* C := alpha*A^T*B + alpha*B^T*A + beta*C */
        for (int j = 0; j < n; j++) {
            int start = is_lower ? j : 0;
            int end = is_lower ? n : j + 1;
            for (int i = start; i < end; i++) {
                float sum = 0.0f;
                for (int l = 0; l < k; l++) {
                    sum += A[l + i * lda] * B[l + j * ldb];
                    sum += B[l + i * ldb] * A[l + j * lda];
                }
                C[i + j * ldc] += alpha * sum;
            }
        }
    } else {
        /* C := alpha*A*B^T + alpha*B*A^T + beta*C */
        for (int j = 0; j < n; j++) {
            int start = is_lower ? j : 0;
            int end = is_lower ? n : j + 1;
            for (int i = start; i < end; i++) {
                float sum = 0.0f;
                for (int l = 0; l < k; l++) {
                    sum += A[i + l * lda] * B[j + l * ldb];
                    sum += B[i + l * ldb] * A[j + l * lda];
                }
                C[i + j * ldc] += alpha * sum;
            }
        }
    }
}

