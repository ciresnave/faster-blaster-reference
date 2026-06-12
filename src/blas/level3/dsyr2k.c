/**
 * @file dsyr2k.c
 * @brief Reference implementation of DSYR2K (Double precision symmetric rank-2k update)
 */

#include <blas_reference.h>

static int syr2k_real_trans_valid(char trans) {
    return trans == 'N' || trans == 'n' || trans == 'T' || trans == 't' || trans == 'C' || trans == 'c';
}

static int syr2k_uplo_valid(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

void dsyr2k_ref(char uplo, char trans, int n, int k, double alpha,
                const double *A, int lda, const double *B, int ldb,
                double beta, double *C, int ldc) {
    int is_lower;
    int is_trans;
    int do_multiply;

    if (!C || n <= 0)
        return;
    if (!syr2k_uplo_valid(uplo) || !syr2k_real_trans_valid(trans) || ldc < n)
        return;

    is_lower = (uplo == 'L' || uplo == 'l');
    is_trans = (trans == 'T' || trans == 't' || trans == 'C' || trans == 'c');
    do_multiply = (alpha != 0.0 && k > 0);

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

    for (int j = 0; j < n; j++) {
        int start = is_lower ? j : 0;
        int end = is_lower ? n : j + 1;
        for (int i = start; i < end; i++) {
            C[i + j * ldc] *= beta;
        }
    }
    
    if (is_trans) {
        for (int j = 0; j < n; j++) {
            int start = is_lower ? j : 0;
            int end = is_lower ? n : j + 1;
            for (int i = start; i < end; i++) {
                double sum = 0.0;
                for (int l = 0; l < k; l++) {
                    sum += A[l + i * lda] * B[l + j * ldb];
                    sum += B[l + i * ldb] * A[l + j * lda];
                }
                C[i + j * ldc] += alpha * sum;
            }
        }
    } else {
        for (int j = 0; j < n; j++) {
            int start = is_lower ? j : 0;
            int end = is_lower ? n : j + 1;
            for (int i = start; i < end; i++) {
                double sum = 0.0;
                for (int l = 0; l < k; l++) {
                    sum += A[i + l * lda] * B[j + l * ldb];
                    sum += B[i + l * ldb] * A[j + l * lda];
                }
                C[i + j * ldc] += alpha * sum;
            }
        }
    }
}

