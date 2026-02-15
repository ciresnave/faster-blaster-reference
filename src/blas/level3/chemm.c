#include "../../../include/blas_attributes.h"
#include "blas_complex.h"
#include <complex.h>
/*
 *
 * @file chemm.c
 * @brief Reference implementation of CHEMM (Complex
 * Hermitian Matrix-Matrix * multiply)
 *
 * CHEMM: C := alpha*A*B + beta*C or C
 * := alpha*B*A + beta*C
 * where A is
 * hermitian */
BLAS_L3_KERNEL
void chemm_(const char *side, const char *uplo, const int *m, const int *n, const float_complex *alpha,
            const float_complex *A, const int *lda, const float_complex *B, const int *ldb, const float_complex *beta,
            float_complex *C, const int *ldc) {
    int i, j, k;
    float_complex temp1, temp2;
    int nrow = (*side == 'L' || *side == 'l') ? *m : *n;
    if (*m <= 0 || *n <= 0)
        return; // Scale C by beta
    if (__real__(*beta) == 0.0f && __imag__(*beta) == 0.0f) {
        for (j = 0; j < *n; j++) {
            for (i = 0; i < *m; i++) {
                C[i + j * (*ldc)] = (0.0f + 1.0fi * 0.0f);
            }
        }
    } else if (*beta != ((1.0f + 1.0fi * 0.0f))) {
        for (j = 0; j < *n; j++) {
            for (i = 0; i < *m; i++) {
                C[i + j * (*ldc)] *= (*beta);
            }
        }
    }
    if (__real__(*alpha) == 0.0f && __imag__(*alpha) == 0.0f)
        return;
    // A on the left: C := alpha * A * B + C
    if (*side == 'L' || *side == 'l') {
        for (j = 0; j < *n; j++) {
            for (i = 0; i < *m; i++) {
                temp1 = *alpha * B[i + j * (*ldb)];
                temp2 = (0.0f + 1.0fi * 0.0f);
                if (*uplo == 'U' || *uplo == 'u') { // Upper hermitian
                    for (k = 0; k < i; k++) {
                        C[k + j * (*ldc)] += temp1 * A[k + i * (*lda)];
                        temp2 +=
                            (__real__(A[k + i * (*lda)]) - __imag__(A[k + i * (*lda)]) * 1.0fi) * B[k + j * (*ldb)];
                    } // Diagonal is real for hermitian
                    temp2 += __real__(A[i + i * (*lda)]) * B[i + j * (*ldb)];
                } else { // Lower hermitian
                    temp2 = __real__(A[i + i * (*lda)]) * B[i + j * (*ldb)];
                    for (k = i + 1; k < *m; k++) {
                        C[k + j * (*ldc)] += temp1 * A[k + i * (*lda)];
                        temp2 +=
                            (__real__(A[k + i * (*lda)]) - __imag__(A[k + i * (*lda)]) * 1.0fi) * B[k + j * (*ldb)];
                    }
                }
                C[i + j * (*ldc)] += *alpha * temp2;
            }
        }
    } else { // A on the right: C := alpha*B*A + C
        for (j = 0; j < *n; j++) {
            for (i = 0; i < *m; i++) {
                temp1 = (0.0f + 1.0fi * 0.0f);
                if (*uplo == 'U' || *uplo == 'u') {
                    for (k = 0; k <= j; k++) {
                        temp1 += B[i + k * (*ldb)] * A[k + j * (*lda)];
                    }
                    for (k = j + 1; k < *n; k++) {
                        temp1 +=
                            B[i + k * (*ldb)] * (__real__(A[j + k * (*lda)]) - __imag__(A[j + k * (*lda)]) * 1.0fi);
                    }
                } else {
                    for (k = 0; k < j; k++) {
                        temp1 +=
                            B[i + k * (*ldb)] * (__real__(A[j + k * (*lda)]) - __imag__(A[j + k * (*lda)]) * 1.0fi);
                    }
                    for (k = j; k < *n; k++) {
                        temp1 += B[i + k * (*ldb)] * A[k + j * (*lda)];
                    }
                }
                C[i + j * (*ldc)] += *alpha * temp1;
            }
        }
    }
}
