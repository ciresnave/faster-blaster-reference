#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <complex.h>

/**
 * @file zherk.c
 * @brief ZHERK - double_complex Hermitian Rank-K Update
 * C := alpha*A*A**H + beta*C  or  C := alpha*A**H*A + beta*C  */
BLAS_L3_KERNEL
void zherk_(const char *uplo, const char *trans, const int *n, const int *k, const double *alpha,
            const double_complex *A, const int *lda, const double *beta, double_complex *C, const int *ldc) {
    int i, j, l;
    double temp;
    if (*n <= 0)
        return;
    if ((*beta == 1.0 && *alpha == 0.0) || *k == 0)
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
                C[j + j * (*ldc)] = *beta * __real__(C[j + j * (*ldc)]);
            } else {
                C[j + j * (*ldc)] = *beta * __real__(C[j + j * (*ldc)]);
                for (i = j + 1; i < *n; i++)
                    C[i + j * (*ldc)] *= *beta;
            }
        }
    }
    if (*alpha == 0.0)
        return;
    if (*trans == 'N' || *trans == 'n') {
        if (*uplo == 'U' || *uplo == 'u') {
            for (j = 0; j < *n; j++) {
                for (i = 0; i <= j; i++) {
                    if (i == j) {
                        temp = 0.0;
                        for (l = 0; l < *k; l++) {
                            temp += __real__(A[i + l * (*lda)] *
                                             (__real__(A[j + l * (*lda)]) - __imag__(A[j + l * (*lda)]) * 1.0i));
                        }
                        C[j + j * (*ldc)] = *alpha * temp + *beta * __real__(C[j + j * (*ldc)]);
                    } else {
                        double_complex ctemp = (0.0 + 1.0i * 0.0);
                        for (l = 0; l < *k; l++) {
                            ctemp +=
                                A[i + l * (*lda)] * (__real__(A[j + l * (*lda)]) - __imag__(A[j + l * (*lda)]) * 1.0i);
                        }
                        C[i + j * (*ldc)] = *alpha * ctemp + C[i + j * (*ldc)];
                    }
                }
            }
        } else {
            for (j = 0; j < *n; j++) {
                for (i = j; i < *n; i++) {
                    if (i == j) {
                        temp = 0.0;
                        for (l = 0; l < *k; l++) {
                            temp += __real__(A[i + l * (*lda)] *
                                             (__real__(A[j + l * (*lda)]) - __imag__(A[j + l * (*lda)]) * 1.0i));
                        }
                        C[j + j * (*ldc)] = *alpha * temp + *beta * __real__(C[j + j * (*ldc)]);
                    } else {
                        double_complex ctemp = (0.0 + 1.0i * 0.0);
                        for (l = 0; l < *k; l++) {
                            ctemp +=
                                A[i + l * (*lda)] * (__real__(A[j + l * (*lda)]) - __imag__(A[j + l * (*lda)]) * 1.0i);
                        }
                        C[i + j * (*ldc)] = *alpha * ctemp + C[i + j * (*ldc)];
                    }
                }
            }
        }
    } else {
        if (*uplo == 'U' || *uplo == 'u') {
            for (j = 0; j < *n; j++) {
                for (i = 0; i <= j; i++) {
                    if (i == j) {
                        temp = 0.0;
                        for (l = 0; l < *k; l++) {
                            temp += __real__((__real__(A[l + i * (*lda)]) - __imag__(A[l + i * (*lda)]) * 1.0i) *
                                             A[l + j * (*lda)]);
                        }
                        C[j + j * (*ldc)] = *alpha * temp + *beta * __real__(C[j + j * (*ldc)]);
                    } else {
                        double_complex ctemp = (0.0 + 1.0i * 0.0);
                        for (l = 0; l < *k; l++) {
                            ctemp +=
                                (__real__(A[l + i * (*lda)]) - __imag__(A[l + i * (*lda)]) * 1.0i) * A[l + j * (*lda)];
                        }
                        C[i + j * (*ldc)] = *alpha * ctemp + C[i + j * (*ldc)];
                    }
                }
            }
        } else {
            for (j = 0; j < *n; j++) {
                for (i = j; i < *n; i++) {
                    if (i == j) {
                        temp = 0.0;
                        for (l = 0; l < *k; l++) {
                            temp += __real__((__real__(A[l + i * (*lda)]) - __imag__(A[l + i * (*lda)]) * 1.0i) *
                                             A[l + j * (*lda)]);
                        }
                        C[j + j * (*ldc)] = *alpha * temp + *beta * __real__(C[j + j * (*ldc)]);
                    } else {
                        double_complex ctemp = (0.0 + 1.0i * 0.0);
                        for (l = 0; l < *k; l++) {
                            ctemp +=
                                (__real__(A[l + i * (*lda)]) - __imag__(A[l + i * (*lda)]) * 1.0i) * A[l + j * (*lda)];
                        }
                        C[i + j * (*ldc)] = *alpha * ctemp + C[i + j * (*ldc)];
                    }
                }
            }
        }
    }
}
