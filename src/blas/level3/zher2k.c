#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <complex.h>

/**
 * @file zher2k.c
 * @brief ZHER2K - double_complex Hermitian Rank-2K Update
 * C := alpha*A*B**H + conj(alpha)*B*A**H + beta*C
 * or C := alpha*A**H*B + conj(alpha)*B**H*A + beta*C  */
BLAS_L3_KERNEL
void zher2k_(const char *trans, const char *uplo, const int *n, const int *k, const double_complex *alpha,
             const double_complex *A, const int *lda, const double_complex *B, const int *ldb, const double *beta,
             double_complex *C, const int *ldc) {
    int i, j, l;
    double_complex temp1, temp2;
    if (*n <= 0)
        return;
    if ((*beta == 1.0 && (__real__(*alpha) == 0.0 && __imag__(*alpha) == 0.0)) || *k == 0)
        return; // Scale C by beta
    if (*beta == 0.0) {
        for (j = 0; j < *n; j++) {
            if (*uplo == 'U' || *uplo == 'u') {
                for (i = 0; i <= j; i++)
                    C[i + j * (*ldc)] = (0.0 + 1.0i * 0.0);
            } else {
                for (i = j; i < *n; i++)
                    C[i + j * (*ldc)] = (0.0 + 1.0i * 0.0);
            }
        }
    } else if (*beta != 1.0) {
        for (j = 0; j < *n; j++) {
            if (*uplo == 'U' || *uplo == 'u') {
                for (i = 0; i <= j; i++)
                    C[i + j * (*ldc)] *= *beta;
            } else {
                for (i = j; i < *n; i++)
                    C[i + j * (*ldc)] *= *beta;
            }
        }
    }
    if (__real__(*alpha) == 0.0 && __imag__(*alpha) == 0.0)
        return;
    if (*trans == 'N' || *trans == 'n') {
        if (*uplo == 'U' || *uplo == 'u') {
            for (j = 0; j < *n; j++) {
                for (i = 0; i <= j; i++) {
                    temp1 = (0.0 + 1.0i * 0.0);
                    temp2 = (0.0 + 1.0i * 0.0);
                    for (l = 0; l < *k; l++) {
                        temp1 += A[i + l * (*lda)] * (__real__(B[j + l * (*ldb)]) - __imag__(B[j + l * (*ldb)]) * 1.0i);
                        temp2 += B[i + l * (*ldb)] * (__real__(A[j + l * (*lda)]) - __imag__(A[j + l * (*lda)]) * 1.0i);
                    }
                    if (i == j) {
                        C[i + j * (*ldc)] =
                            *beta * __real__(C[i + j * (*ldc)]) +
                            __real__(*alpha * temp1 + (__real__(*alpha) - __imag__(*alpha) * 1.0i) * temp2);
                    } else {
                        C[i + j * (*ldc)] =
                            C[i + j * (*ldc)] + *alpha * temp1 + (__real__(*alpha) - __imag__(*alpha) * 1.0i) * temp2;
                    }
                }
            }
        } else {
            for (j = 0; j < *n; j++) {
                for (i = j; i < *n; i++) {
                    temp1 = (0.0 + 1.0i * 0.0);
                    temp2 = (0.0 + 1.0i * 0.0);
                    for (l = 0; l < *k; l++) {
                        temp1 += A[i + l * (*lda)] * (__real__(B[j + l * (*ldb)]) - __imag__(B[j + l * (*ldb)]) * 1.0i);
                        temp2 += B[i + l * (*ldb)] * (__real__(A[j + l * (*lda)]) - __imag__(A[j + l * (*lda)]) * 1.0i);
                    }
                    if (i == j) {
                        C[i + j * (*ldc)] =
                            *beta * __real__(C[i + j * (*ldc)]) +
                            __real__(*alpha * temp1 + (__real__(*alpha) - __imag__(*alpha) * 1.0i) * temp2);
                    } else {
                        C[i + j * (*ldc)] =
                            C[i + j * (*ldc)] + *alpha * temp1 + (__real__(*alpha) - __imag__(*alpha) * 1.0i) * temp2;
                    }
                }
            }
        }
    } else {
        if (*uplo == 'U' || *uplo == 'u') {
            for (j = 0; j < *n; j++) {
                for (i = 0; i <= j; i++) {
                    temp1 = (0.0 + 1.0i * 0.0);
                    temp2 = (0.0 + 1.0i * 0.0);
                    for (l = 0; l < *k; l++) {
                        temp1 += (__real__(A[l + i * (*lda)]) - __imag__(A[l + i * (*lda)]) * 1.0i) * B[l + j * (*ldb)];
                        temp2 += (__real__(B[l + i * (*ldb)]) - __imag__(B[l + i * (*ldb)]) * 1.0i) * A[l + j * (*lda)];
                    }
                    if (i == j) {
                        C[i + j * (*ldc)] =
                            *beta * __real__(C[i + j * (*ldc)]) +
                            __real__(*alpha * temp1 + (__real__(*alpha) - __imag__(*alpha) * 1.0i) * temp2);
                    } else {
                        C[i + j * (*ldc)] =
                            C[i + j * (*ldc)] + *alpha * temp1 + (__real__(*alpha) - __imag__(*alpha) * 1.0i) * temp2;
                    }
                }
            }
        } else {
            for (j = 0; j < *n; j++) {
                for (i = j; i < *n; i++) {
                    temp1 = (0.0 + 1.0i * 0.0);
                    temp2 = (0.0 + 1.0i * 0.0);
                    for (l = 0; l < *k; l++) {
                        temp1 += (__real__(A[l + i * (*lda)]) - __imag__(A[l + i * (*lda)]) * 1.0i) * B[l + j * (*ldb)];
                        temp2 += (__real__(B[l + i * (*ldb)]) - __imag__(B[l + i * (*ldb)]) * 1.0i) * A[l + j * (*lda)];
                    }
                    if (i == j) {
                        C[i + j * (*ldc)] =
                            *beta * __real__(C[i + j * (*ldc)]) +
                            __real__(*alpha * temp1 + (__real__(*alpha) - __imag__(*alpha) * 1.0i) * temp2);
                    } else {
                        C[i + j * (*ldc)] =
                            C[i + j * (*ldc)] + *alpha * temp1 + (__real__(*alpha) - __imag__(*alpha) * 1.0i) * temp2;
                    }
                }
            }
        }
    }
}
