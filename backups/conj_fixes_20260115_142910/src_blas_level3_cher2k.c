#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <complex.h>

/**
 * @file cher2k.c
 * @brief CHER2K - Complex Hermitian Rank-2K Update
 * C := alpha*A*B**H + conj(alpha)*B*A**H +
 * beta*C  * or C := alpha*A**H*B + conj(alpha)*B**H*A + beta*C  */
BLAS_L3_KERNEL
void cher2k_(const char *trans, const char *uplo, const int *n, const int *k, const float_complex *alpha,
             const float_complex *A, const int *lda, const float_complex *B, const int *ldb, const float *beta,
             float_complex *C, const int *ldc) {
    int i, j, l;
    float_complex temp1, temp2;
    if (*n <= 0)
        return;
    if ((*beta == 1.0f && cabsf(*alpha) == 0.0f) || *k == 0)
        return;
    // Scale C by beta
    if (*beta == 0.0f) {
        for (j = 0; j < *n; j++) {
            if (*uplo == 'U' || *uplo == 'u') {
                for (i = 0; i <= j; i++) {
                    C[i + j * (*ldc)] = (0.0f + I * 0.0f);
                }
            } else {
                for (i = j; i < *n; i++) {
                    C[i + j * (*ldc)] = (0.0f + I * 0.0f);
                }
            }
        }
    } else if (*beta != 1.0f) {
        for (j = 0; j < *n; j++) {
            if (*uplo == 'U' || *uplo == 'u') {
                for (i = 0; i <= j; i++) {
                    C[i + j * (*ldc)] *= *beta;
                }
            } else {
                for (i = j; i < *n; i++) {
                    C[i + j * (*ldc)] *= *beta;
                }
            }
        }
    }
    if (cabsf(*alpha) == 0.0f)
        return;
    if (*trans == 'N' || *trans == 'n') { // C := alpha*A*B**H + conj(alpha)*B*A**H + beta*C         if (*uplo
                == 'U' || *uplo == 'u') {
                    for (j = 0; j < *n; j++) {
                        for (i = 0; i <= j; i++) {
                            temp1 = (0.0f + I * 0.0f);
                            temp2 = (0.0f + I * 0.0f);
                            for (l = 0; l < *k; l++) {
                                temp1 += A[i + l * (*lda)] * conjf(B[j + l * (*ldb)]);
                                temp2 += B[i + l * (*ldb)] * conjf(A[j + l * (*lda)]);
                            }
                            if (i == j) {
                                C[i + j * (*ldc)] = *beta * __real__(C[i + j * (*ldc)]) +
                                                    __real__(*alpha * temp1 + conjf(*alpha) * temp2);
                            } else {
                                C[i + j * (*ldc)] = C[i + j * (*ldc)] + *alpha * temp1 + conjf(*alpha) * temp2;
                            }
                        }
                    }
                }
                else {
                    for (j = 0; j < *n; j++) {
                        for (i = j; i < *n; i++) {
                            temp1 = (0.0f + I * 0.0f);
                            temp2 = (0.0f + I * 0.0f);
                            for (l = 0; l < *k; l++) {
                                temp1 += A[i + l * (*lda)] * conjf(B[j + l * (*ldb)]);
                                temp2 += B[i + l * (*ldb)] * conjf(A[j + l * (*lda)]);
                            }
                            if (i == j) {
                                C[i + j * (*ldc)] = *beta * __real__(C[i + j * (*ldc)]) +
                                                    __real__(*alpha * temp1 + conjf(*alpha) * temp2);
                            } else {
                                C[i + j * (*ldc)] = C[i + j * (*ldc)] + *alpha * temp1 + conjf(*alpha) * temp2;
                            }
                        }
                    }
                }
    } else { // C := alpha*A**H*B + conj(alpha)*B**H*A + beta*C         if (*uplo
                == 'U' || *uplo == 'u') {
                    for (j = 0; j < *n; j++) {
                        for (i = 0; i <= j; i++) {
                            temp1 = (0.0f + I * 0.0f);
                            temp2 = (0.0f + I * 0.0f);
                            for (l = 0; l < *k; l++) {
                                temp1 += conjf(A[l + i * (*lda)]) * B[l + j * (*ldb)];
                                temp2 += conjf(B[l + i * (*ldb)]) * A[l + j * (*lda)];
                            }
                            if (i == j) {
                                C[i + j * (*ldc)] = *beta * __real__(C[i + j * (*ldc)]) +
                                                    __real__(*alpha * temp1 + conjf(*alpha) * temp2);
                            } else {
                                C[i + j * (*ldc)] = C[i + j * (*ldc)] + *alpha * temp1 + conjf(*alpha) * temp2;
                            }
                        }
                    }
                }
                else {
                    for (j = 0; j < *n; j++) {
                        for (i = j; i < *n; i++) {
                            temp1 = (0.0f + I * 0.0f);
                            temp2 = (0.0f + I * 0.0f);
                            for (l = 0; l < *k; l++) {
                                temp1 += conjf(A[l + i * (*lda)]) * B[l + j * (*ldb)];
                                temp2 += conjf(B[l + i * (*ldb)]) * A[l + j * (*lda)];
                            }
                            if (i == j) {
                                C[i + j * (*ldc)] = *beta * __real__(C[i + j * (*ldc)]) +
                                                    __real__(*alpha * temp1 + conjf(*alpha) * temp2);
                            } else {
                                C[i + j * (*ldc)] = C[i + j * (*ldc)] + *alpha * temp1 + conjf(*alpha) * temp2;
                            }
                        }
                    }
                }
    }
}

