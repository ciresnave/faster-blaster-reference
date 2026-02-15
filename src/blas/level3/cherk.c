#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <complex.h>

/**
 * @file cherk.c
 * @brief CHERK - Complex Hermitian Rank-K Update
 * C := alpha*A*A**H + beta*C  or  C := alpha*A**H*A + beta*C  */
BLAS_L3_KERNEL
void cherk_(const char *uplo, const char *trans, const int *n, const int *k, const float *alpha, const float_complex *A,
            const int *lda, const float *beta, float_complex *C, const int *ldc) {
    int i, j, l;
    float temp;
    if (*n <= 0)
        return;
    if ((*beta == 1.0f && *alpha == 0.0f) || *k == 0)
        return;
    // Scale C by beta
    if (*beta == 0.0f) {
        for (j = 0; j < *n; j++) {
            if (*uplo == 'U' || *uplo == 'u') {
                for (i = 0; i <= j; i++) {
                    C[i + j * (*ldc)] = (0.0f + 1.0fi * 0.0f);
                }
            } else {
                for (i = j; i < *n; i++) {
                    C[i + j * (*ldc)] = (0.0f + 1.0fi * 0.0f);
                }
            }
        }
    } else if (*beta != 1.0f) {
        for (j = 0; j < *n; j++) {
            if (*uplo == 'U' || *uplo == 'u') {
                for (i = 0; i <= j; i++) {
                    C[i + j * (*ldc)] *= *beta;
                }
                C[j + j * (*ldc)] = *beta * __real__(C[j + j * (*ldc)]);
            } else {
                C[j + j * (*ldc)] = *beta * __real__(C[j + j * (*ldc)]);
                for (i = j + 1; i < *n; i++) {
                    C[i + j * (*ldc)] *= *beta;
                }
            }
        }
    }
    if (*alpha == 0.0f)
        return;
    if (*trans == 'N' || *trans == 'n') { // C := alpha*A*A**H + beta*C
        if (*uplo == 'U' || *uplo == 'u') {
            for (j = 0; j < *n; j++) {
                for (i = 0; i <= j; i++) {
                    temp = 0.0f;
                    for (l = 0; l < *k; l++) {
                        temp += __real__(A[i + l * (*lda)] *
                                         (__real__(A[j + l * (*lda)]) - __imag__(A[j + l * (*lda)]) * 1.0fi));
                    }
                    if (i == j) {
                        C[j + j * (*ldc)] = *alpha * temp + *beta * __real__(C[j + j * (*ldc)]);
                    } else {
                        float_complex ctemp = (0.0f + 1.0fi * 0.0f);
                        for (l = 0; l < *k; l++) {
                            ctemp +=
                                A[i + l * (*lda)] * (__real__(A[j + l * (*lda)]) - __imag__(A[j + l * (*lda)]) * 1.0fi);
                        }
                        C[i + j * (*ldc)] = *alpha * ctemp + C[i + j * (*ldc)];
                    }
                }
            }
        } else {
            for (j = 0; j < *n; j++) {
                for (i = j; i < *n; i++) {
                    if (i == j) {
                        temp = 0.0f;
                        for (l = 0; l < *k; l++) {
                            temp += __real__(A[i + l * (*lda)] *
                                             (__real__(A[j + l * (*lda)]) - __imag__(A[j + l * (*lda)]) * 1.0fi));
                        }
                        C[j + j * (*ldc)] = *alpha * temp + *beta * __real__(C[j + j * (*ldc)]);
                    } else {
                        float_complex ctemp = (0.0f + 1.0fi * 0.0f);
                        for (l = 0; l < *k; l++) {
                            ctemp +=
                                A[i + l * (*lda)] * (__real__(A[j + l * (*lda)]) - __imag__(A[j + l * (*lda)]) * 1.0fi);
                        }
                        C[i + j * (*ldc)] = *alpha * ctemp + C[i + j * (*ldc)];
                    }
                }
            }
        }
    } else { // C := alpha*A**H*A + beta*C
        if (*uplo == 'U' || *uplo == 'u') {
            for (j = 0; j < *n; j++) {
                for (i = 0; i <= j; i++) {
                    if (i == j) {
                        temp = 0.0f;
                        for (l = 0; l < *k; l++) {
                            temp += __real__((__real__(A[l + i * (*lda)]) - __imag__(A[l + i * (*lda)]) * 1.0fi) *
                                             A[l + j * (*lda)]);
                        }
                        C[j + j * (*ldc)] = *alpha * temp + *beta * __real__(C[j + j * (*ldc)]);
                    } else {
                        float_complex ctemp = (0.0f + 1.0fi * 0.0f);
                        for (l = 0; l < *k; l++) {
                            ctemp +=
                                (__real__(A[l + i * (*lda)]) - __imag__(A[l + i * (*lda)]) * 1.0fi) * A[l + j * (*lda)];
                        }
                        C[i + j * (*ldc)] = *alpha * ctemp + C[i + j * (*ldc)];
                    }
                }
            }
        } else {
            for (j = 0; j < *n; j++) {
                for (i = j; i < *n; i++) {
                    if (i == j) {
                        temp = 0.0f;
                        for (l = 0; l < *k; l++) {
                            temp += __real__((__real__(A[l + i * (*lda)]) - __imag__(A[l + i * (*lda)]) * 1.0fi) *
                                             A[l + j * (*lda)]);
                        }
                        C[j + j * (*ldc)] = *alpha * temp + *beta * __real__(C[j + j * (*ldc)]);
                    } else {
                        float_complex ctemp = (0.0f + 1.0fi * 0.0f);
                        for (l = 0; l < *k; l++) {
                            ctemp +=
                                (__real__(A[l + i * (*lda)]) - __imag__(A[l + i * (*lda)]) * 1.0fi) * A[l + j * (*lda)];
                        }
                        C[i + j * (*ldc)] = *alpha * ctemp + C[i + j * (*ldc)];
                    }
                }
            }
        }
    }
}
