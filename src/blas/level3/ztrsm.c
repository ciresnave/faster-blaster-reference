#include "../../../include/blas_attributes.h"
#include "blas_complex.h"
/* * * @file ztrsm.c * @brief ZTRSM - double_complex Triangular Solve with
 * Multiple Right-Hand * Sides * Solves op(A)*X = alpha*B or X*op(A) = alpha*B *
 * where op(A) = A, A**T, or A**H */
BLAS_L3_KERNEL
void ztrsm_ref(char side, char uplo, char transa, char diag, int m, int n, double_complex alpha, double_complex *a,
            int lda, double_complex *b, int ldb) {
    if (!a || !b || m <= 0 || n <= 0)
        return;
    int lside = (side == 'L' || side == 'l');
    int upper = (uplo == 'U' || uplo == 'u');
    int nounit = (diag == 'N' || diag == 'n');
    int noconj = (transa == 'T' || transa == 't');
    int notrans = (transa == 'N' || transa == 'n');
    if (__real__(alpha) == 0.0 && __imag__(alpha) == 0.0) {
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                b[i + j * (ldb)] = (0.0 + 1.0i * 0.0);
            }
        }
        return;
    }
    if (lside) { // Solve op(A)*X = alpha*B
        if (notrans) {
            if (upper) {
                for (int j = 0; j < n; j++) {
                    if (alpha != ((1.0 + 1.0i * 0.0))) {
                        for (int i = 0; i < m; i++) {
                            b[i + j * (ldb)] *= alpha;
                        }
                    }
                    for (int k = m - 1; k >= 0; k--) {
                        if (b[k + j * (ldb)] != 0.0) {
                            if (nounit)
                                b[k + j * (ldb)] /= a[k + k * (lda)];
                            for (int i = 0; i < k; i++) {
                                b[i + j * //
                                          (ldb)] -= b[k + j * (ldb)] * a[i + k * (lda)];
                            }
                        }
                    }
                }
            } else {
                for (int j = 0; j < n; j++) {
                    if (alpha != ((1.0 + 1.0i * 0.0))) {
                        for (int i = 0; i < m; i++) {
                            b[i + j * (ldb)] *= alpha;
                        }
                    }
                    for (int k = 0; k < m; k++) {
                        if (b[k + j * (ldb)] != 0.0) {
                            if (nounit)
                                b[k + j * (ldb)] /= a[k + k * (lda)];
                            for (int i = k + 1; i < m; i++) {
                                b[i + j * (ldb)] -= b[k + j * (ldb)] * a[i + k * (lda)];
                            }
                        }
                    }
                }
            }
        } else {
            if (upper) {
                for (int j = 0; j < n; j++) {
                    for (int i = 0; i < m; i++) {
                        double_complex temp = alpha * b[i + j * (ldb)];
                        if (noconj) {
                            for (int k = 0; k < i; k++) {
                                temp -= a[k + i * (lda)] * b[k + j * (ldb)];
                            }
                            if (nounit)
                                temp /= a[i + i * (lda)];
                        } else {
                            for (int k = 0; k < i; k++) {
                                temp -= (__real__(a[k + i * (lda)]) - __imag__(a[k + i * (lda)]) * 1.0i) *
                                        b[k + j * (ldb)];
                            }
                            if (nounit)
                                temp /= (__real__(a[i + i * (lda)]) - __imag__(a[i + i * (lda)]) * 1.0i);
                        }
                        b[i + j * (ldb)] = temp;
                    }
                }
            } else {
                for (int j = 0; j < n; j++) {
                    for (int i = m - 1; i >= 0; i--) {
                        double_complex temp = alpha * b[i + j * (ldb)];
                        if //
                            (noconj) {
                            for (int k = i + 1; k < m; k++) {
                                temp -= a[k + i * (lda)] * b[k + j * (ldb)];
                            }
                            if (nounit)
                                temp /= a[i + i * (lda)];
                        } else {
                            for (int k = i + 1; k < m; k++) {
                                temp -= (__real__(a[k + i * (lda)]) - __imag__(a[k + i * (lda)]) * 1.0i) *
                                        b[k + j * (ldb)];
                            }
                            if (nounit)
                                temp /= (__real__(a[i + i * (lda)]) - __imag__(a[i + i * (lda)]) * 1.0i);
                        }
                        b[i + j * (ldb)] = temp;
                    }
                }
            }
        }
    } else { // Solve X*op(A) = alpha*B
        if (notrans) {
            if (upper) {
                for (int j = 0; j < n; j++) {
                    if (alpha != ((1.0 + 1.0i * 0.0))) {
                        for (int i = 0; i < m; //
                             i++) {
                            b[i + j * (ldb)] *= alpha;
                        }
                    }
                    for (int k = 0; k < j; k++) {
                        if (a[k + j * (lda)] != 0.0) {
                            for (int i = 0; i < m; i++) {
                                b[i + j * (ldb)] -= a[k + j * (lda)] * b[i + k * (ldb)];
                            }
                        }
                    }
                    if (nounit) {
                        double_complex temp = 1.0 / a[j + j * (lda)];
                        for (int i = 0; i < m; i++) {
                            b[i + j * (ldb)] *= temp;
                        }
                    }
                }
            } else {
                for (int j = n - 1; j >= 0; j--) {
                    if (alpha != ((1.0 + 1.0i * 0.0))) {
                        for (int i = 0; i < m; i++) {
                            b[i + j * (ldb)] *= alpha;
                        }
                    }
                    for (int k = j + 1; k < n; k++) {
                        if (a[k + j * (lda)] != 0.0) {
                            for (int i = 0; i < m; i++) {
                                b[i + j * (ldb)] -= a[k + j * (lda)] * b[i + k * (ldb)];
                            }
                        }
                    }
                    if (nounit) {
                        double_complex temp = 1.0 / a[j + j * (lda)];
                        for (int i = 0; i < m; i++) {
                            b[i + j * (ldb)] *= temp;
                        }
                    }
                }
            }
        } else {
            if (upper) {
                for (int k = n - 1; k >= 0; k--) {
                    if (nounit) {
                        double_complex temp =
                            noconj ? (1.0 / a[k + k * (lda)])
                                   : (1.0 / (__real__(a[k + k * (lda)]) - __imag__(a[k + k * (lda)]) * 1.0i));
                        for (int i = 0; i < m; i++) {
                            b[i + k * (ldb)] *= temp;
                        }
                    }
                    for (int j = 0; j < k; j++) {
                        double_complex temp = noconj
                                                  ? a[j + k * (lda)]
                                                  : (__real__(a[j + k * (lda)]) - __imag__(a[j + k * (lda)]) * 1.0i);
                        if (temp != 0.0) {
                            for (int i = 0; i < m; i++) {
                                b[i + j * (ldb)] -= temp * b[i + k * (ldb)];
                            }
                        }
                    }
                    if (alpha != ((1.0 + 1.0i * 0.0))) {
                        for (int i = 0; i < m; i++) {
                            b[i + k * (ldb)] *= alpha;
                        }
                    }
                }
            } else {
                for (int k = 0; k < n; k++) {
                    if (nounit) {
                        double_complex temp =
                            noconj ? (1.0 / a[k + k * (lda)])
                                   : (1.0 / (__real__(a[k + k * (lda)]) - __imag__(a[k + k * (lda)]) * 1.0i));
                        for (int i = 0; i < m; i++) {
                            b[i + k * (ldb)] *= temp;
                        }
                    }
                    for (int j = k + 1; j < n; j++) {
                        double_complex temp = noconj
                                                  ? a[j + k * (lda)]
                                                  : (__real__(a[j + k * (lda)]) - __imag__(a[j + k * (lda)]) * 1.0i);
                        if (temp != 0.0) {
                            for (int i = 0; i < m; i++) {
                                b[i + j * (ldb)] -= temp * b[i + k * (ldb)];
                            }
                        }
                    }
                    if (alpha != ((1.0 + 1.0i * 0.0))) {
                        for (int i = 0; i < m; i++) {
                            b[i + k * (ldb)] *= alpha;
                        }
                    }
                }
            }
        }
    }
}


/* Fortran-compatible wrapper for ZTRSM */
FBR_EXPORT void ztrsm_(char *side, char *uplo, char *transa, char *diag,
            int *m, int *n,
            double _Complex *alpha, const double _Complex *a, int *lda,
            double _Complex *b, int *ldb) {
    if (*m <= 0 || *n <= 0) return;
    ztrsm_ref(*side, *uplo, *transa, *diag, *m, *n, *alpha, a, *lda, b, *ldb);
}
