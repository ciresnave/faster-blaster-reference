/**
 * @file ztpmv.c
 * @brief Reference implementation of ZTPMV (Complex double precision packed triangular matrix-vector)
 *
 * ZTPMV: x := op(A) * x where A is triangular packed and op(A) is A, A^T, or A^H.
 */

#include <blas_reference.h>
#include <stdlib.h>

static double_complex triangular_packed_entry_d(const double_complex *ap, int n, int upper, int unit_diag, int row,
                                                int col) {
    if (row == col) {
        if (unit_diag) {
            return cset(1.0, 0.0);
        }

        if (upper) {
            return ap[((col * (col + 1)) / 2) + row];
        }

        return ap[(col * n) - ((col * (col - 1)) / 2) + (row - col)];
    }

    if (upper) {
        if (row < col) {
            return ap[((col * (col + 1)) / 2) + row];
        }
    } else {
        if (row > col) {
            return ap[(col * n) - ((col * (col - 1)) / 2) + (row - col)];
        }
    }

    return cset(0.0, 0.0);
}

BLAS_L2_KERNEL void ztpmv_ref(char uplo, char trans, char diag, int n, const double_complex *ap, double_complex *x,
                              int incx) {
    int upper;
    int unit_diag;
    int x_start;
    int conjugate_transpose;
    double_complex *x_copy;

    if (n <= 0 || incx == 0) {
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
                a_val = triangular_packed_entry_d(ap, n, upper, unit_diag, row, col);
            } else {
                a_val = triangular_packed_entry_d(ap, n, upper, unit_diag, col, row);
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
BLAS_L2_KERNEL void ztpmv_(char *uplo, char *trans, char *diag, int *n, double_complex *ap, double_complex *x,
                           int *incx) {
    if (!uplo || !trans || !diag || !n || !ap || !x || !incx) {
        return;
    }
    ztpmv_ref(*uplo, *trans, *diag, *n, ap, x, *incx);
}

