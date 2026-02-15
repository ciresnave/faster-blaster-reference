#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <complex.h>

/**
 * @file csyrk.c
 * @brief CSYRK - Complex Symmetric Rank-K Update
 * C := alpha*A*A**T + beta*C  or  C := alpha*A**T*A + beta*C  */
BLAS_L3_KERNEL
void csyrk_(char *uplo, char *trans, int *n, int *k, float_complex *alpha, float_complex *a, int *lda,
            float_complex *beta, float_complex *c, int *ldc) {
    if (!a || !c || *n <= 0)
        return;
    if ((*beta == ((1.0f + 1.0fi * 0.0f)) && (__real__(*alpha) == 0.0f && __imag__(*alpha) == 0.0f)) || *k == 0)
        return;
    int upper = (*uplo == 'U' || *uplo == 'u');
    int notrans = (*trans == 'N' || *trans == 'n'); // Scale C by beta
    if (__real__(*beta) == 0.0f && __imag__(*beta) == 0.0f) {
        for (int j = 0; j < *n; j++) {
            if (upper) {
                for (int i = 0; i <= j; i++)
                    c[i + j * (*ldc)] = (0.0f + 1.0fi * 0.0f);
            } else {
                for (int i = j; i < *n; i++)
                    c[i + j * (*ldc)] = (0.0f + 1.0fi * 0.0f);
            }
        }
    } else if (*beta != ((1.0f + 1.0fi * 0.0f))) {
        for (int j = 0; j < *n; j++) {
            if (upper) {
                for (int i = 0; i <= j; i++)
                    c[i + j * (*ldc)] *= *beta;
            } else {
                for (int i = j; i < *n; i++)
                    c[i + j * (*ldc)] *= *beta;
            }
        }
    }
    if (__real__(*alpha) == 0.0f && __imag__(*alpha) == 0.0f)
        return;
    if (notrans) { // C := alpha*A*A**T + beta*C
        if (upper) {
            for (int j = 0; j < *n; j++) {
                for (int i = 0; i <= j; i++) {
                    float_complex temp = (0.0f + 1.0fi * 0.0f);
                    for (int l = 0; l < *k; l++) {
                        temp += a[i + l * (*lda)] * a[j + l * (*lda)];
                    }
                    c[i + j * (*ldc)] += *alpha * temp;
                }
            }
        } else {
            for (int j = 0; j < *n; j++) {
                for (int i = j; i < *n; i++) {
                    float_complex temp = (0.0f + 1.0fi * 0.0f);
                    for (int l = 0; l < *k; l++) {
                        temp += a[i + l * (*lda)] * a[j + l * (*lda)];
                    }
                    c[i + j * (*ldc)] += *alpha * temp;
                }
            }
        }
    } else { // C := alpha*A**T*A + beta*C
        if (upper) {
            for (int j = 0; j < *n; j++) {
                for (int i = 0; i <= j; i++) {
                    float_complex temp = (0.0f + 1.0fi * 0.0f);
                    for (int l = 0; l < *k; l++) {
                        temp += a[l + i * (*lda)] * a[l + j * (*lda)];
                    }
                    c[i + j * (*ldc)] += *alpha * temp;
                }
            }
        } else {
            for (int j = 0; j < *n; j++) {
                for (int i = j; i < *n; i++) {
                    float_complex temp = (0.0f + 1.0fi * 0.0f);
                    for (int l = 0; l < *k; l++) {
                        temp += a[l + i * (*lda)] * a[l + j * (*lda)];
                    }
                    c[i + j * (*ldc)] += *alpha * temp;
                }
            }
        }
    }
}
