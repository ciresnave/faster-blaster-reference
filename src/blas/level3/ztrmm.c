#include "../../../include/blas_attributes.h"
#include "blas_complex.h"
#include <complex.h>
/* * * @file ztrmm.c * @brief ZTRMM - double_complex Triangular Matrix-Matrix
 * Multiply * B := * alpha*op(A)*B or B := alpha*B*op(A) * where op(A) = A,
 * A**T, or A**H */
BLAS_L3_KERNEL
void ztrmm_(char *side, char *uplo, char *transa, char *diag, int *m, int *n, double_complex *alpha, double_complex *a,
            int *lda, double_complex *b, int *ldb) {
    if (!a || !b || *m <= 0 || *n <= 0)
        return;
    if (__real__(*alpha) == 0.0 && __imag__(*alpha) == 0.0) {
        for (int j = 0; j < *n; j++) {
            for (int i = 0; i < *m; i++) {
                b[i + j * (*ldb)] = (0.0 + 1.0i * 0.0);
            }
        }
        return;
    }
    int lside = (*side == 'L' || *side == 'l');
    int upper = (*uplo == 'U' || *uplo == 'u');
    int nounit = (*diag == 'N' || *diag == 'n');
    int noconj = (*transa == 'T' || *transa == 't');
    int notrans = (*transa == 'N' || *transa == 'n');
    if (lside) { // B := alpha*op(A)*B
        if (notrans) {
            if (upper) {
                for (int j = 0; j < *n; j++) {
                    for (int k = *m - 1; k >= 0; k--) {
                        double_complex temp = *alpha * b[k + j * (*ldb)];
                        b[k + j * (*ldb)] = temp;
                        for (int i = 0; i < k; i++) {
                            b[i + j * (*ldb)] += temp * a[i + k * (*lda)];
                        }
                        if (nounit)
                            b[k + j * (*ldb)] *= a[k + k * (*lda)];
                    }
                }
            } else {
                for (int j = 0; j < *n; j++) {
                    for (int k = 0; k < *m; k++) {
                        double_complex temp = *alpha * b[k + j * (*ldb)];
                        b[k + j * (*ldb)] = temp;
                        for (int i = k + 1; i < *m; i++) {
                            b[i + j * (*ldb)] += temp * a[i + k * (*lda)];
                        }
                        if (nounit)
                            b[k + j * (*ldb)] *= a[k + k * (*lda)];
                    }
                }
            }
        } else {
            if (upper) {
                for (int j = 0; j < *n; j++) {
                    for (int i = 0; i < *m; i++) {
                        double_complex temp = b[i + j * (*ldb)];
                        if (noconj) {
                            if (nounit)
                                temp *= a[i + i * (*lda)];
                            for (int k = 0; k < i; k++) {
                                temp += a[k + i * (*lda)] * b[k + j * (*ldb)];
                            }
                        } else {
                            if (nounit)
                                temp *= (__real__(a[i + i * (*lda)]) - __imag__(a[i + i * (*lda)]) * 1.0i);
                            for (int k = 0; k < i; k++) {
                                temp += (__real__(a[k + i * (*lda)]) - __imag__(a[k + i * (*lda)]) * 1.0i) *
                                        b[k + j * (*ldb)];
                            }
                        }
                        b[i + j * (*ldb)] = *alpha * temp;
                    }
                }
            } else {
                for (int j = 0; j < *n; j++) {
                    for (int i = *m - 1; i >= 0; i--) {
                        double_complex temp = b[i + j * (*ldb)];
                        if (noconj) {
                            if (nounit)
                                temp *= a[i + i * (*lda)];
                            for (int k = i + 1; k < *m; k++) {
                                temp += a[k + i * (*lda)] * b[k + j * (*ldb)];
                            }
                        } else {
                            if (nounit)
                                temp *= (__real__(a[i + i * (*lda)]) - __imag__(a[i + i * (*lda)]) * 1.0i);
                            for (int k = i + 1; k < *m; k++) {
                                temp += (__real__(a[k + i * (*lda)]) - __imag__(a[k + i * (*lda)]) * 1.0i) *
                                        b[k + j * (*ldb)];
                            }
                        }
                        b[i + j * (*ldb)] = *alpha * temp;
                    }
                }
            }
        }
    } else { // B := alpha*B*op(A)
        if (notrans) {
            if (upper) {
                for (int j = 0; j < *n; j++) {
                    double_complex temp = *alpha;
                    if (nounit)
                        temp *= a[j + j * (*lda)];
                    for (int i = 0; i < *m; i++) {
                        b[i + j * (*ldb)] *= temp;
                    }
                    for (int k = 0; k < j; k++) {
                        temp = *alpha * a[k + j * (*lda)];
                        for (int i = 0; i < *m; i++) {
                            b[i + j * (*ldb)] += temp * b[i + k * (*ldb)];
                        }
                    }
                }
            } else {
                for (int j = *n - 1; j >= 0; j--) {
                    double_complex temp = *alpha;
                    if (nounit)
                        temp *= a[j + j * (*lda)];
                    for (int i = 0; i < *m; i++) {
                        b[i + j * (*ldb)] *= temp;
                    }
                    for (int k = j + 1; k < *n; k++) {
                        temp = *alpha * a[k + j * (*lda)];
                        for (int i = 0; i < *m; i++) {
                            b[i + j * (*ldb)] += temp * b[i + k * (*ldb)];
                        }
                    }
                }
            }
        } else { // trans or conj-trans
            if (upper) {
                for (int k = *n - 1; k >= 0; k--) {
                    for (int j = k + 1; j < *n; j++) {
                        double_complex temp = noconj
                                                  ? a[k + j * (*lda)]
                                                  : (__real__(a[k + j * (*lda)]) - __imag__(a[k + j * (*lda)]) * 1.0i);
                        temp *= *alpha;
                        for (int i = 0; i < *m; i++) {
                            b[i + j * (*ldb)] += temp * b[i + k * (*ldb)];
                        }
                    }
                    double_complex temp = *alpha;
                    if (nounit)
                        temp *= (noconj ? a[k + k * (*lda)]
                                        : (__real__(a[k + k * (*lda)]) - __imag__(a[k + k * (*lda)]) * 1.0i));
                    if (temp != ((1.0 + 1.0i * 0.0))) {
                        for (int i = 0; i < *m; i++) {
                            b[i + k * (*ldb)] *= temp;
                        }
                    }
                }
            } else {
                for (int k = 0; k < *n; k++) {
                    for (int j = 0; j < k; j++) {
                        double_complex temp = noconj
                                                  ? a[k + j * (*lda)]
                                                  : (__real__(a[k + j * (*lda)]) - __imag__(a[k + j * (*lda)]) * 1.0i);
                        temp *= *alpha;
                        for (int i = 0; i < *m; i++) {
                            b[i + j * (*ldb)] += temp * b[i + k * (*ldb)];
                        }
                    }
                    double_complex temp = *alpha;
                    if (nounit)
                        temp *= (noconj ? a[k + k * (*lda)]
                                        : (__real__(a[k + k * (*lda)]) - __imag__(a[k + k * (*lda)]) * 1.0i));
                    if (temp != ((1.0 + 1.0i * 0.0))) {
                        for (int i = 0; i < *m; i++) {
                            b[i + k * (*ldb)] *= temp;
                        }
                    }
                }
            }
        }
    }
}
