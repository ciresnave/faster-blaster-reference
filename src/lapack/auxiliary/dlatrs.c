#include <stdint.h>

#include <blas_reference.h>

#include <math.h>

extern void xerbla_(char *srname, int *info);
extern double dlamch_(char *cmach);

static int dlatrs_lsame(char lhs, char rhs) {
    if (lhs >= 'a' && lhs <= 'z') {
        lhs = (char)(lhs - ('a' - 'A'));
    }
    if (rhs >= 'a' && rhs <= 'z') {
        rhs = (char)(rhs - ('a' - 'A'));
    }
    return lhs == rhs;
}

static double dlatrs_triangular_entry(const double *a, int lda, int upper, int unit_diag, int row, int col) {
    if (row == col) {
        return unit_diag ? 1.0 : a[row + (col * lda)];
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : 0.0;
    }

    return (row > col) ? a[row + (col * lda)] : 0.0;
}

static double dlatrs_operator_entry(const double *a, int lda, int upper, int unit_diag, int transpose, int row,
                                    int col) {
    if (transpose) {
        return dlatrs_triangular_entry(a, lda, upper, unit_diag, col, row);
    }

    return dlatrs_triangular_entry(a, lda, upper, unit_diag, row, col);
}

static void dlatrs_compute_cnorm(char uplo, int n, const double *a, int lda, double *cnorm) {
    int upper = dlatrs_lsame(uplo, 'U');

    for (int col = 0; col < n; ++col) {
        double sum = 0.0;

        if (upper) {
            for (int row = 0; row < col; ++row) {
                sum += fabs(a[row + (col * lda)]);
            }
        } else {
            for (int row = col + 1; row < n; ++row) {
                sum += fabs(a[row + (col * lda)]);
            }
        }

        cnorm[col] = sum;
    }
}

static double dlatrs_max_abs(int n, const double *x) {
    double max_value = 0.0;

    for (int i = 0; i < n; ++i) {
        double magnitude = fabs(x[i]);

        if (magnitude > max_value) {
            max_value = magnitude;
        }
    }

    return max_value;
}

static void dlatrs_scale_vector(int n, double factor, double *x) {
    if (factor == 1.0) {
        return;
    }

    for (int i = 0; i < n; ++i) {
        x[i] *= factor;
    }
}

LAPACK_AUX FBR_EXPORT void dlatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, double *a, int *lda,
                                   double *x, double *scale, double *cnorm, int *info) {
    char precision_code = 'P';
    char safe_minimum_code = 'S';
    int n_val;
    int lda_val;
    int upper;
    int transpose;
    int unit_diag;
    int solve_upper;
    double precision;
    double smlnum;
    double bignum;

    if (!uplo || !trans || !diag || !normin || !n || !a || !lda || !x || !scale || !cnorm || !info) {
        return;
    }

    n_val = *n;
    lda_val = *lda;
    upper = dlatrs_lsame(*uplo, 'U');
    transpose = !dlatrs_lsame(*trans, 'N');
    unit_diag = dlatrs_lsame(*diag, 'U');

    *info = 0;
    *scale = 1.0;

    if (!upper && !dlatrs_lsame(*uplo, 'L')) {
        *info = -1;
    } else if (!dlatrs_lsame(*trans, 'N') && !dlatrs_lsame(*trans, 'T') && !dlatrs_lsame(*trans, 'C')) {
        *info = -2;
    } else if (!unit_diag && !dlatrs_lsame(*diag, 'N')) {
        *info = -3;
    } else if (!dlatrs_lsame(*normin, 'N') && !dlatrs_lsame(*normin, 'Y')) {
        *info = -4;
    } else if (n_val < 0) {
        *info = -5;
    } else if (lda_val < ((n_val > 0) ? n_val : 1)) {
        *info = -7;
    }

    if (*info != 0) {
        int parameter = -*info;

        xerbla_("DLATRS", &parameter);
        return;
    }

    if (n_val == 0) {
        return;
    }

    if (dlatrs_lsame(*normin, 'N')) {
        dlatrs_compute_cnorm(*uplo, n_val, a, lda_val, cnorm);
    }

    precision = dlamch_(&precision_code);
    if (precision == 0.0) {
        precision = 1.0;
    }
    smlnum = dlamch_(&safe_minimum_code) / precision;
    bignum = 1.0 / smlnum;
    solve_upper = transpose ? !upper : upper;

    for (int row = solve_upper ? (n_val - 1) : 0; solve_upper ? (row >= 0) : (row < n_val);
         row += solve_upper ? -1 : 1) {
        double max_before = dlatrs_max_abs(n_val, x);
        double row_bound = cnorm[row] + 1.0;

        if (max_before > 0.0 && row_bound > 0.0 && max_before > bignum / row_bound) {
            double factor = (0.5 * bignum) / (max_before * row_bound);

            if (factor < 1.0) {
                dlatrs_scale_vector(n_val, factor, x);
                *scale *= factor;
            }
        }

        double rhs = x[row];

        if (solve_upper) {
            for (int col = row + 1; col < n_val; ++col) {
                rhs -= dlatrs_operator_entry(a, lda_val, upper, unit_diag, transpose, row, col) * x[col];
            }
        } else {
            for (int col = 0; col < row; ++col) {
                rhs -= dlatrs_operator_entry(a, lda_val, upper, unit_diag, transpose, row, col) * x[col];
            }
        }

        if (!unit_diag) {
            double diagonal = dlatrs_operator_entry(a, lda_val, upper, 0, transpose, row, row);
            double diagonal_abs = fabs(diagonal);
            double rhs_abs = fabs(rhs);

            if (diagonal_abs == 0.0) {
                for (int i = 0; i < n_val; ++i) {
                    x[i] = 0.0;
                }
                x[row] = 1.0;
                *scale = 0.0;
                return;
            }

            if (rhs_abs > 0.0 && diagonal_abs < 1.0 && rhs_abs > diagonal_abs * bignum) {
                double factor = (0.5 * diagonal_abs * bignum) / rhs_abs;

                if (factor < 1.0) {
                    dlatrs_scale_vector(n_val, factor, x);
                    rhs *= factor;
                    *scale *= factor;
                }
            }

            rhs /= diagonal;
        }

        if (fabs(rhs) > bignum) {
            double factor = (0.5 * bignum) / fabs(rhs);

            if (factor < 1.0) {
                dlatrs_scale_vector(n_val, factor, x);
                rhs *= factor;
                *scale *= factor;
            }
        }

        x[row] = rhs;
    }
}
