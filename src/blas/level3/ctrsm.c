#include "../../../include/blas_attributes.h"
#include "blas_complex.h"

#include <stdlib.h>

static int trsm_side_valid(char side) {
    return side == 'L' || side == 'l' || side == 'R' || side == 'r';
}

static int trsm_uplo_valid(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int trsm_complex_trans_valid(char transa) {
    return transa == 'N' || transa == 'n' || transa == 'T' || transa == 't' || transa == 'C' || transa == 'c';
}

static int trsm_diag_valid(char diag) {
    return diag == 'U' || diag == 'u' || diag == 'N' || diag == 'n';
}

/*
 * @file ctrsm.c
 * @brief CTRSM - Complex triangular solve with multiple right-hand sides
 *
 * Solves op(A) * X = alpha * B or X * op(A) = alpha * B,
 * where op(A) is A, A^T, or A^H.
 */

static float_complex triangular_dense_entry_f(const float_complex *a, int lda, int upper, int unit_diag, int row,
                                              int col) {
    if (row == col) {
        return unit_diag ? (float_complex)1.0F : a[row + (col * lda)];
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : (float_complex)0.0F;
    }

    return (row > col) ? a[row + (col * lda)] : (float_complex)0.0F;
}

static float_complex op_triangular_dense_entry_f(const float_complex *a, int lda, int upper, int unit_diag, char transa,
                                                 int row, int col) {
    float_complex value;

    if (transa == 'N' || transa == 'n') {
        return triangular_dense_entry_f(a, lda, upper, unit_diag, row, col);
    }

    value = triangular_dense_entry_f(a, lda, upper, unit_diag, col, row);
    if (transa == 'C' || transa == 'c') {
        value = __builtin_conjf(value);
    }

    return value;
}

BLAS_L3_KERNEL void ctrsm_ref(char side, char uplo, char transa, char diag, int m, int n, float_complex alpha,
                              const float_complex *a, int lda, float_complex *b, int ldb) {
    int left;
    int upper;
    int unit_diag;
    int op_upper;
    float_complex *rhs;

    if (!b || m <= 0 || n <= 0) {
        return;
    }

    if (!trsm_side_valid(side) || !trsm_uplo_valid(uplo) || !trsm_complex_trans_valid(transa) ||
        !trsm_diag_valid(diag) || ldb < m) {
        return;
    }

    if (alpha == csetf(0.0F, 0.0F)) {
        for (int col = 0; col < n; ++col) {
            for (int row = 0; row < m; ++row) {
                b[row + (col * ldb)] = (float_complex)0.0F;
            }
        }
        return;
    }

    left = (side == 'L' || side == 'l');
    upper = (uplo == 'U' || uplo == 'u');
    unit_diag = (diag == 'U' || diag == 'u');
    op_upper = (transa == 'N' || transa == 'n') ? upper : !upper;

    if (!a || lda < (left ? m : n)) {
        return;
    }

    rhs = (float_complex *)malloc((size_t)m * (size_t)n * sizeof(*rhs));

    if (!rhs) {
        return;
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            rhs[row + (col * m)] = alpha * b[row + (col * ldb)];
        }
    }

    if (left) {
        if (op_upper) {
            for (int col = 0; col < n; ++col) {
                for (int row = m - 1; row >= 0; --row) {
                    float_complex sum = rhs[row + (col * m)];

                    for (int k = row + 1; k < m; ++k) {
                        float_complex a_val = op_triangular_dense_entry_f(a, lda, upper, unit_diag, transa, row, k);
                        sum -= a_val * rhs[k + (col * m)];
                    }

                    if (!unit_diag) {
                        float_complex diag_val = op_triangular_dense_entry_f(a, lda, upper, 0, transa, row, row);
                        sum /= diag_val;
                    }

                    rhs[row + (col * m)] = sum;
                }
            }
        } else {
            for (int col = 0; col < n; ++col) {
                for (int row = 0; row < m; ++row) {
                    float_complex sum = rhs[row + (col * m)];

                    for (int k = 0; k < row; ++k) {
                        float_complex a_val = op_triangular_dense_entry_f(a, lda, upper, unit_diag, transa, row, k);
                        sum -= a_val * rhs[k + (col * m)];
                    }

                    if (!unit_diag) {
                        float_complex diag_val = op_triangular_dense_entry_f(a, lda, upper, 0, transa, row, row);
                        sum /= diag_val;
                    }

                    rhs[row + (col * m)] = sum;
                }
            }
        }
    } else {
        if (op_upper) {
            for (int row = 0; row < m; ++row) {
                for (int col = 0; col < n; ++col) {
                    float_complex sum = rhs[row + (col * m)];

                    for (int k = 0; k < col; ++k) {
                        float_complex a_val = op_triangular_dense_entry_f(a, lda, upper, unit_diag, transa, k, col);
                        sum -= rhs[row + (k * m)] * a_val;
                    }

                    if (!unit_diag) {
                        float_complex diag_val = op_triangular_dense_entry_f(a, lda, upper, 0, transa, col, col);
                        sum /= diag_val;
                    }

                    rhs[row + (col * m)] = sum;
                }
            }
        } else {
            for (int row = 0; row < m; ++row) {
                for (int col = n - 1; col >= 0; --col) {
                    float_complex sum = rhs[row + (col * m)];

                    for (int k = col + 1; k < n; ++k) {
                        float_complex a_val = op_triangular_dense_entry_f(a, lda, upper, unit_diag, transa, k, col);
                        sum -= rhs[row + (k * m)] * a_val;
                    }

                    if (!unit_diag) {
                        float_complex diag_val = op_triangular_dense_entry_f(a, lda, upper, 0, transa, col, col);
                        sum /= diag_val;
                    }

                    rhs[row + (col * m)] = sum;
                }
            }
        }
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            b[row + (col * ldb)] = rhs[row + (col * m)];
        }
    }

    free(rhs);
}

/* Fortran-compatible wrapper for CTRSM */
void ctrsm_(char *side, char *uplo, char *transa, char *diag,
            int *m, int *n,
            float _Complex *alpha, const float _Complex *a, int *lda,
            float _Complex *b, int *ldb) {
    if (*m <= 0 || *n <= 0) {
        return;
    }
    ctrsm_ref(*side, *uplo, *transa, *diag, *m, *n, *alpha, a, *lda, b, *ldb);
}
