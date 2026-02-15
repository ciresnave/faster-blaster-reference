#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <complex.h>

/**
 * @file zsyrk.c
 * @brief ZSYRK - double_complex Symmetric Rank-K Update
 * C := alpha*A*A**T + beta*C  or  C := alpha*A**T*A + beta*C  */
BLAS_L3_KERNEL
void zsyrk_(char *uplo, char *trans, int *n, int *k, double_complex *alpha, double_complex *a, int *lda,
            double_complex *beta, double_complex *c, int *ldc) {
    if (!a || !c || *n <= 0)
        return;
    if ((*beta == ((1.0 + 1.0i * 0.0)) && (__real__(*alpha) == 0.0 && __imag__(*alpha) == 0.0)) || *k == 0)
        return;
    int upper = (*uplo == 'U' || *uplo == 'u');
    int notrans = (*trans == 'N' || *trans == 'n'); // Scale C by beta
    if (__real__(*beta) == 0.0 && __imag__(*beta) == 0.0) {
        for (int j = 0; j < *n; j++) {
            if (upper) {
                for (int i = 0; i <= j; i++)
                    c[i + j * (*ldc)] = (0.0 + 1.0i * 0.0);
            } else {
                for (int i = j; i < *n; i++)
                    c[i + j * (*ldc)] = (0.0 + 1.0i * 0.0);
            }
        }
    } else if (*beta != ((1.0 + 1.0i * 0.0))) {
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
    if (__real__(*alpha) == 0.0 && __imag__(*alpha) == 0.0)
        return;
    if (notrans) {
        if (upper) {
            for (int j = 0; j < *n; j++) {
                for (int i = 0; i <= j; i++) {
                    double_complex temp = (0.0 + 1.0i * 0.0);
                    for (int l = 0; l < *k; l++) {
                        temp += a[i + l * (*lda)] * a[j + l * (*lda)];
                    }
                    c[i + j * (*ldc)] += *alpha * temp;
                }
            }
        } else {
            for (int j = 0; j < *n; j++) {
                for (int i = j; i < *n; i++) {
                    double_complex temp = (0.0 + 1.0i * 0.0);
                    for (int l = 0; l < *k; l++) {
                        temp += a[i + l * (*lda)] * a[j + l * (*lda)];
                    }
                    c[i + j * (*ldc)] += *alpha * temp;
                }
            }
        }
    } else {
        if (upper) {
            for (int j = 0; j < *n; j++) {
                for (int i = 0; i <= j; i++) {
                    double_complex temp = (0.0 + 1.0i * 0.0);
                    for (int l = 0; l < *k; l++) {
                        temp += a[l + i * (*lda)] * a[l + j * (*lda)];
                    }
                    c[i + j * (*ldc)] += *alpha * temp;
                }
            }
        } else {
            for (int j = 0; j < *n; j++) {
                for (int i = j; i < *n; i++) {
                    double_complex temp = (0.0 + 1.0i * 0.0);
                    for (int l = 0; l < *k; l++) {
                        temp += a[l + i * (*lda)] * a[l + j * (*lda)];
                    }
                    c[i + j * (*ldc)] += *alpha * temp;
                }
            }
        }
    }
}
