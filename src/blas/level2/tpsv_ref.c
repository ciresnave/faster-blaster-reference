/*
 * tpsv_ref.c - Packed Triangular Solve - Reference Implementation
 * 
 * Solves triangular system with packed matrix storage
 * Part of Batch 20: STPSV/DTPSV (2 operations, stubs for C/Z and transpose variants)
 */

#include "../../../include/blas_l2_reference.h"

static float stpsv_triangular_packed_entry(const float *ap, int n, int upper, int unit_diag, int row, int col) {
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

static float stpsv_operator_entry(const float *ap, int n, int upper, int unit_diag, char trans, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return stpsv_triangular_packed_entry(ap, n, upper, unit_diag, row, col);
    }

    {
        int source_row = col;
        int source_col = row;

        return stpsv_triangular_packed_entry(ap, n, upper, unit_diag, source_row, source_col);
    }
}

static double dtpsv_triangular_packed_entry(const double *ap, int n, int upper, int unit_diag, int row, int col) {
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

static double dtpsv_operator_entry(const double *ap, int n, int upper, int unit_diag, char trans, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return dtpsv_triangular_packed_entry(ap, n, upper, unit_diag, row, col);
    }

    {
        int source_row = col;
        int source_col = row;

        return dtpsv_triangular_packed_entry(ap, n, upper, unit_diag, source_row, source_col);
    }
}

/* ========================================================================= */
/* STPSV - BLAS Level 2: Packed Triangular Solve (Single Precision)         */
/* ========================================================================= */

void stpsv_ref(char uplo, char trans, char diag, int n, const float *ap, float *x, int incx) {
    int upper;
    int unit_diag;
    int solve_upper;
    int x_start;
    float rhs[n];

    if (n <= 0 || incx == 0) {
        return;
    }

    upper = (uplo == 'U' || uplo == 'u');
    unit_diag = (diag == 'U' || diag == 'u');
    solve_upper = (trans == 'N' || trans == 'n') ? upper : !upper;
    x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        rhs[i] = x[x_start + (i * incx)];
    }

    if (solve_upper) {
        for (int row = n - 1; row >= 0; --row) {
            float sum = rhs[row];

            for (int col = row + 1; col < n; ++col) {
                sum -= stpsv_operator_entry(ap, n, upper, unit_diag, trans, row, col) * rhs[col];
            }

            if (!unit_diag) {
                float diagonal = stpsv_operator_entry(ap, n, upper, 0, trans, row, row);

                if (diagonal == 0.0F) {
                    return;
                }
                sum /= diagonal;
            }

            rhs[row] = sum;
        }
    } else {
        for (int row = 0; row < n; ++row) {
            float sum = rhs[row];

            for (int col = 0; col < row; ++col) {
                sum -= stpsv_operator_entry(ap, n, upper, unit_diag, trans, row, col) * rhs[col];
            }

            if (!unit_diag) {
                float diagonal = stpsv_operator_entry(ap, n, upper, 0, trans, row, row);

                if (diagonal == 0.0F) {
                    return;
                }
                sum /= diagonal;
            }

            rhs[row] = sum;
        }
    }

    for (int i = 0; i < n; ++i) {
        x[x_start + (i * incx)] = rhs[i];
    }
}

/* ========================================================================= */
/* DTPSV - BLAS Level 2: Packed Triangular Solve (Double Precision)         */
/* ========================================================================= */

void dtpsv_ref(char uplo, char trans, char diag, int n,
               const double *ap, double *x, int incx)
{
    int upper;
    int unit_diag;
    int solve_upper;
    int x_start;
    double rhs[n];

    if (n <= 0 || incx == 0) {
        return;
    }

    upper = (uplo == 'U' || uplo == 'u');
    unit_diag = (diag == 'U' || diag == 'u');
    solve_upper = (trans == 'N' || trans == 'n') ? upper : !upper;
    x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        rhs[i] = x[x_start + (i * incx)];
    }

    if (solve_upper) {
        for (int row = n - 1; row >= 0; --row) {
            double sum = rhs[row];

            for (int col = row + 1; col < n; ++col) {
                sum -= dtpsv_operator_entry(ap, n, upper, unit_diag, trans, row, col) * rhs[col];
            }

            if (!unit_diag) {
                double diagonal = dtpsv_operator_entry(ap, n, upper, 0, trans, row, row);

                if (diagonal == 0.0) {
                    return;
                }
                sum /= diagonal;
            }

            rhs[row] = sum;
        }
    } else {
        for (int row = 0; row < n; ++row) {
            double sum = rhs[row];

            for (int col = 0; col < row; ++col) {
                sum -= dtpsv_operator_entry(ap, n, upper, unit_diag, trans, row, col) * rhs[col];
            }

            if (!unit_diag) {
                double diagonal = dtpsv_operator_entry(ap, n, upper, 0, trans, row, row);

                if (diagonal == 0.0) {
                    return;
                }
                sum /= diagonal;
            }

            rhs[row] = sum;
        }
    }

    for (int i = 0; i < n; ++i) {
        x[x_start + (i * incx)] = rhs[i];
    }
}

/* ctpsv_ref and ztpsv_ref are implemented in ctpsv.c and ztpsv.c */
