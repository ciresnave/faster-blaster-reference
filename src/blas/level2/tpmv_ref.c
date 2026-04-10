/*
 * tpmv_ref.c - Packed Triangular Matrix-Vector - Reference Implementation
 * 
 * Computes triangular matrix-vector product with packed storage
 * Part of Batch 19: STPMV/DTPMV (2 operations, stubs for C/Z and transpose variants)
 */

#include "../../../include/blas_l2_reference.h"

#define SAFE_MIN 1e-15f
#define SAFE_MIN_DOUBLE 1e-308

static float stpmv_triangular_packed_entry(const float *ap, int n, int upper, int unit_diag, int row, int col) {
    if (row == col) {
        if (unit_diag) {
            return 1.0F;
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

    return 0.0F;
}

static double dtpmv_triangular_packed_entry(const double *ap, int n, int upper, int unit_diag, int row, int col) {
    if (row == col) {
        if (unit_diag) {
            return 1.0;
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

    return 0.0;
}

/* ========================================================================= */
/* STPMV - BLAS Level 2: Packed Triangular Matrix-Vector (Single Precision) */
/* ========================================================================= */

void stpmv_ref(char uplo, char trans, char diag, int n, const float *ap, float *x, int incx) {
    int upper;
    int unit_diag;
    int x_start;
    float x_copy[n];

    if (n <= 0 || incx == 0) {
        return;
    }

    upper = (uplo == 'U' || uplo == 'u');
    unit_diag = (diag == 'U' || diag == 'u');
    x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        x_copy[i] = x[x_start + (i * incx)];
    }

    for (int row = 0; row < n; ++row) {
        float sum = 0.0F;

        for (int col = 0; col < n; ++col) {
            float a_val;

            if (trans == 'N' || trans == 'n') {
                a_val = stpmv_triangular_packed_entry(ap, n, upper, unit_diag, row, col);
            } else {
                int source_row = col;
                int source_col = row;

                a_val = stpmv_triangular_packed_entry(ap, n, upper, unit_diag, source_row, source_col);
            }

            sum += a_val * x_copy[col];
        }

        x[x_start + (row * incx)] = sum;
    }
}

/* ========================================================================= */
/* DTPMV - BLAS Level 2: Packed Triangular Matrix-Vector (Double Precision) */
/* ========================================================================= */

void dtpmv_ref(char uplo, char trans, char diag, int n, const double *ap, double *x, int incx) {
    int upper;
    int unit_diag;
    int x_start;
    double x_copy[n];

    if (n <= 0 || incx == 0) {
        return;
    }

    upper = (uplo == 'U' || uplo == 'u');
    unit_diag = (diag == 'U' || diag == 'u');
    x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        x_copy[i] = x[x_start + (i * incx)];
    }

    for (int row = 0; row < n; ++row) {
        double sum = 0.0;

        for (int col = 0; col < n; ++col) {
            double a_val;

            if (trans == 'N' || trans == 'n') {
                a_val = dtpmv_triangular_packed_entry(ap, n, upper, unit_diag, row, col);
            } else {
                int source_row = col;
                int source_col = row;

                a_val = dtpmv_triangular_packed_entry(ap, n, upper, unit_diag, source_row, source_col);
            }

            sum += a_val * x_copy[col];
        }

        x[x_start + (row * incx)] = sum;
    }
}

/* ctpmv_ref and ztpmv_ref are implemented in ctpmv.c and ztpmv.c */
