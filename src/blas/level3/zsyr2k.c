#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <complex.h>

/**
 * @file zsyr2k.c
 * @brief ZSYR2K - double_complex Symmetric Rank-2K Update
 * C := alpha*A*B**T + alpha*B*A**T + beta*C\
 * or C := alpha*A**T*B + alpha*B**T*A + beta*C  */
BLAS_L3_KERNEL
void zsyr2k_(char *uplo, char *trans, int *n, int *k, double_complex *alpha, double_complex *a, int *lda,
             double_complex *b, int *ldb, double_complex *beta, double_complex *c, int *ldc) {
    if (!a || !b || !c || *n <= 0)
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
                    double_complex temp1 = (0.0 + 1.0i * 0.0);
                    double_complex temp2 = (0.0 + 1.0i * 0.0);
                    for (int l = 0; l < *k; l++) {
                        temp1 += a[i + l * (*lda)] * b[j + l * (*ldb)];
                        temp2 += b[i + l * (*ldb)] * a[j + l * (*lda)];
                    }
                    c[i + j * (*ldc)] += *alpha * temp1 + *alpha * temp2;
                }
            }
        } else {
            for (int j = 0; j < *n; j++) {
                for (int i = j; i < *n; i++) {
                    double_complex temp1 = (0.0 + 1.0i * 0.0);
                    double_complex temp2 = (0.0 + 1.0i * 0.0);
                    for (int l = 0; l < *k; l++) {
                        temp1 += a[i + l * (*lda)] * b[j + l * (*ldb)];
                        temp2 += b[i + l * (*ldb)] * a[j + l * (*lda)];
                    }
                    c[i + j * (*ldc)] += *alpha * temp1 + *alpha * temp2;
                }
            }
        }
    } else {
        if (upper) {
            for (int j = 0; j < *n; j++) {
                for (int i = 0; i <= j; i++) {
                    double_complex temp1 = (0.0 + 1.0i * 0.0);
                    double_complex temp2 = (0.0 + 1.0i * 0.0);
                    for (int l = 0; l < *k; l++) {
                        temp1 += a[l + i * (*lda)] * b[l + j * (*ldb)];
                        temp2 += b[l + i * (*ldb)] * a[l + j * (*lda)];
                    }
                    c[i + j * (*ldc)] += *alpha * temp1 + *alpha * temp2;
                }
            }
        } else {
            for (int j = 0; j < *n; j++) {
                for (int i = j; i < *n; i++) {
                    double_complex temp1 = (0.0 + 1.0i * 0.0);
                    double_complex temp2 = (0.0 + 1.0i * 0.0);
                    for (int l = 0; l < *k; l++) {
                        temp1 += a[l + i * (*lda)] * b[l + j * (*ldb)];
                        temp2 += b[l + i * (*ldb)] * a[l + j * (*lda)];
                    }
                    c[i + j * (*ldc)] += *alpha * temp1 + *alpha * temp2;
                }
            }
        }
    }
}
