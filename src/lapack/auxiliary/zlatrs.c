#include <stdint.h>

#include <blas_reference.h>

#include <math.h>

extern void xerbla_(char *srname, int *info);
extern double dlamch_(char *cmach);

static int zlatrs_lsame(char lhs, char rhs) {
    if (lhs >= 'a' && lhs <= 'z') {
        lhs = (char)(lhs - ('a' - 'A'));
    }
    if (rhs >= 'a' && rhs <= 'z') {
        rhs = (char)(rhs - ('a' - 'A'));
    }
    return lhs == rhs;
}

static double zlatrs_abs1(double _Complex value) {
    return fabs(creal(value)) + fabs(cimag(value));
}

static double _Complex zlatrs_triangular_entry(const double _Complex *a, int lda, int upper, int unit_diag, int row,
                                               int col) {
    if (row == col) {
        return unit_diag ? (double _Complex)1.0 : a[row + (col * lda)];
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : (double _Complex)0.0;
    }

    return (row > col) ? a[row + (col * lda)] : (double _Complex)0.0;
}

static double _Complex zlatrs_operator_entry(const double _Complex *a, int lda, int upper, int unit_diag, char trans,
                                             int row, int col) {
    double _Complex value;

    if (zlatrs_lsame(trans, 'N')) {
        return zlatrs_triangular_entry(a, lda, upper, unit_diag, row, col);
    }

    value = zlatrs_triangular_entry(a, lda, upper, unit_diag, col, row);
    if (zlatrs_lsame(trans, 'C')) {
        value = conj(value);
    }

    return value;
}

static void zlatrs_compute_cnorm(char uplo, int n, const double _Complex *a, int lda, double *cnorm) {
    int upper = zlatrs_lsame(uplo, 'U');

    for (int col = 0; col < n; ++col) {
        double sum = 0.0;

        if (upper) {
            for (int row = 0; row < col; ++row) {
                sum += zlatrs_abs1(a[row + (col * lda)]);
            }
        } else {
            for (int row = col + 1; row < n; ++row) {
                sum += zlatrs_abs1(a[row + (col * lda)]);
            }
        }

        cnorm[col] = sum;
    }
}

static double zlatrs_max_abs1(int n, const double _Complex *x) {
    double max_value = 0.0;

    for (int i = 0; i < n; ++i) {
        double magnitude = zlatrs_abs1(x[i]);

        if (magnitude > max_value) {
            max_value = magnitude;
        }
    }

    return max_value;
}

static void zlatrs_scale_vector(int n, double factor, double _Complex *x) {
    if (factor == 1.0) {
        return;
    }

    for (int i = 0; i < n; ++i) {
        x[i] *= factor;
    }
}

LAPACK_AUX FBR_EXPORT void zlatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, double _Complex *a,
                                   int *lda, double _Complex *x, double *scale, double *cnorm, int *info) {
    char precision_code = 'P';
    char safe_minimum_code = 'S';
    int n_val;
    int lda_val;
    int upper;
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
    upper = zlatrs_lsame(*uplo, 'U');
    unit_diag = zlatrs_lsame(*diag, 'U');

    *info = 0;
    *scale = 1.0;

    if (!upper && !zlatrs_lsame(*uplo, 'L')) {
        *info = -1;
    } else if (!zlatrs_lsame(*trans, 'N') && !zlatrs_lsame(*trans, 'T') && !zlatrs_lsame(*trans, 'C')) {
        *info = -2;
    } else if (!unit_diag && !zlatrs_lsame(*diag, 'N')) {
        *info = -3;
    } else if (!zlatrs_lsame(*normin, 'N') && !zlatrs_lsame(*normin, 'Y')) {
        *info = -4;
    } else if (n_val < 0) {
        *info = -5;
    } else if (lda_val < ((n_val > 0) ? n_val : 1)) {
        *info = -7;
    }

    if (*info != 0) {
        int parameter = -*info;

        xerbla_("ZLATRS", &parameter);
        return;
    }

    if (n_val == 0) {
        return;
    }

    if (zlatrs_lsame(*normin, 'N')) {
        zlatrs_compute_cnorm(*uplo, n_val, a, lda_val, cnorm);
    }

    precision = dlamch_(&precision_code);
    if (precision == 0.0) {
        precision = 1.0;
    }
    smlnum = dlamch_(&safe_minimum_code) / precision;
    bignum = 1.0 / smlnum;
    solve_upper = zlatrs_lsame(*trans, 'N') ? upper : !upper;

    for (int row = solve_upper ? (n_val - 1) : 0; solve_upper ? (row >= 0) : (row < n_val);
         row += solve_upper ? -1 : 1) {
        double max_before = zlatrs_max_abs1(n_val, x);
        double row_bound = cnorm[row] + 1.0;

        if (max_before > 0.0 && row_bound > 0.0 && max_before > bignum / row_bound) {
            double factor = (0.5 * bignum) / (max_before * row_bound);

            if (factor < 1.0) {
                zlatrs_scale_vector(n_val, factor, x);
                *scale *= factor;
            }
        }

        double _Complex rhs = x[row];

        if (solve_upper) {
            for (int col = row + 1; col < n_val; ++col) {
                rhs -= zlatrs_operator_entry(a, lda_val, upper, unit_diag, *trans, row, col) * x[col];
            }
        } else {
            for (int col = 0; col < row; ++col) {
                rhs -= zlatrs_operator_entry(a, lda_val, upper, unit_diag, *trans, row, col) * x[col];
            }
        }

        if (!unit_diag) {
            double _Complex diagonal = zlatrs_operator_entry(a, lda_val, upper, 0, *trans, row, row);
            double diagonal_abs = zlatrs_abs1(diagonal);
            double rhs_abs = zlatrs_abs1(rhs);

            if (diagonal_abs == 0.0) {
                for (int i = 0; i < n_val; ++i) {
                    x[i] = (double _Complex)0.0;
                }
                x[row] = (double _Complex)1.0;
                *scale = 0.0;
                return;
            }

            if (rhs_abs > 0.0 && diagonal_abs < 1.0 && rhs_abs > diagonal_abs * bignum) {
                double factor = (0.5 * diagonal_abs * bignum) / rhs_abs;

                if (factor < 1.0) {
                    zlatrs_scale_vector(n_val, factor, x);
                    rhs *= factor;
                    *scale *= factor;
                }
            }

            rhs /= diagonal;
        }

        if (zlatrs_abs1(rhs) > bignum) {
            double factor = (0.5 * bignum) / zlatrs_abs1(rhs);

            if (factor < 1.0) {
                zlatrs_scale_vector(n_val, factor, x);
                rhs *= factor;
                *scale *= factor;
            }
        }

        x[row] = rhs;
    }
}
