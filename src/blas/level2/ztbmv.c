/**
 * @file ztbmv.c
 * @brief Reference implementation of ZTBMV (Complex double precision triangular banded matrix-vector)
 *
 * ZTBMV: x := op(A) * x where A is triangular banded and op(A) is A, A^T, or A^H.
 */

#include <blas_reference.h>
#include <stdlib.h>

static double_complex triangular_banded_entry_d(const double_complex *a, int lda, int k, int upper, int unit_diag,
                                                int row, int col) {
    if (row == col) {
        if (unit_diag) {
            return cset(1.0, 0.0);
        }

        return upper ? a[k + (col * lda)] : a[col * lda];
    }

    if (upper) {
        if (row < col && (col - row) <= k) {
            return a[(k + row - col) + (col * lda)];
        }
    } else {
        if (row > col && (row - col) <= k) {
            return a[(row - col) + (col * lda)];
        }
    }

    return cset(0.0, 0.0);
}

BLAS_L2_KERNEL void ztbmv_ref(char uplo, char trans, char diag, int n, int k, const double_complex *a, int lda,
                              double_complex *x, int incx) {
    int upper;
    int unit_diag;
    int x_start;
    int conjugate_transpose;
    double_complex *x_copy;

    if (n <= 0 || k < 0 || lda < (k + 1) || incx == 0) {
        return;
    }

    upper = (uplo == 'U' || uplo == 'u');
    unit_diag = (diag == 'U' || diag == 'u');
    x_start = (incx > 0) ? 0 : (1 - n) * incx;
    conjugate_transpose = (trans == 'C' || trans == 'c');
    x_copy = (double_complex *)malloc((size_t)n * sizeof(*x_copy));

    if (!x_copy) {
        return;
    }

    for (int i = 0; i < n; ++i) {
        x_copy[i] = x[x_start + (i * incx)];
    }

    for (int row = 0; row < n; ++row) {
        double_complex sum = cset(0.0, 0.0);

        for (int col = 0; col < n; ++col) {
            double_complex a_val;

            if (trans == 'N' || trans == 'n') {
                a_val = triangular_banded_entry_d(a, lda, k, upper, unit_diag, row, col);
            } else {
                a_val = triangular_banded_entry_d(a, lda, k, upper, unit_diag, col, row);
                if (conjugate_transpose) {
                    a_val = conj(a_val);
                }
            }

            sum += a_val * x_copy[col];
        }

        x[x_start + (row * incx)] = sum;
    }

    free(x_copy);
}

/* Fortran wrapper */
BLAS_L2_KERNEL void ztbmv_(char *uplo, char *trans, char *diag, int *n, int *k, double_complex *a, int *lda,
                           double_complex *x, int *incx) {
    if (!uplo || !trans || !diag || !n || !k || !a || !lda || !x || !incx) {
        return;
    }
    ztbmv_ref(*uplo, *trans, *diag, *n, *k, a, *lda, x, *incx);
}

