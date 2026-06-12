#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

static double _Complex zlahrd_make_complex(double real_part, double imag_part) {
    double _Complex value = 0.0;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void zlahrd_copy_vector(int count, const double _Complex *src, int inc_src, double _Complex *dst, int inc_dst) {
    for (int index = 0; index < count; ++index) {
        dst[index * inc_dst] = src[index * inc_src];
    }
}

static void zlahrd_axpy(int count, double _Complex alpha, const double _Complex *x, int incx, double _Complex *y,
                        int incy) {
    for (int index = 0; index < count; ++index) {
        y[index * incy] += alpha * x[index * incx];
    }
}

static void zlahrd_scale_vector(int count, double _Complex alpha, double _Complex *x, int incx) {
    for (int index = 0; index < count; ++index) {
        x[index * incx] *= alpha;
    }
}

static void zlahrd_conjugate_vector(int count, double _Complex *x, int incx) {
    for (int index = 0; index < count; ++index) {
        x[index * incx] = conj(x[index * incx]);
    }
}

static void zlahrd_gemv(char trans, int m, int n, double _Complex alpha, const double _Complex *a, int lda,
                        const double _Complex *x, int incx, double _Complex beta, double _Complex *y, int incy) {
    if (trans == 'N' || trans == 'n') {
        for (int row = 0; row < m; ++row) {
            double _Complex sum = zlahrd_make_complex(0.0, 0.0);

            for (int column = 0; column < n; ++column) {
                sum += a[row + (column * lda)] * x[column * incx];
            }

            y[row * incy] = (beta * y[row * incy]) + (alpha * sum);
        }
        return;
    }

    for (int column = 0; column < n; ++column) {
        double _Complex sum = zlahrd_make_complex(0.0, 0.0);

        for (int row = 0; row < m; ++row) {
            sum += conj(a[row + (column * lda)]) * x[row * incx];
        }

        y[column * incy] = (beta * y[column * incy]) + (alpha * sum);
    }
}

static void zlahrd_trmv(char uplo, char trans, char diag, int n, const double _Complex *a, int lda,
                        double _Complex *x) {
    const int unit_diagonal = (diag == 'U' || diag == 'u');
    const int conjugate_transpose = (trans == 'C' || trans == 'c');
    const int upper = (uplo == 'U' || uplo == 'u');

    if (conjugate_transpose) {
        if (upper) {
            for (int row = n - 1; row >= 0; --row) {
                double _Complex sum = unit_diagonal ? x[row] : conj(a[row + (row * lda)]) * x[row];

                for (int inner = 0; inner < row; ++inner) {
                    sum += conj(a[inner + (row * lda)]) * x[inner];
                }

                x[row] = sum;
            }
            return;
        }

        for (int row = 0; row < n; ++row) {
            double _Complex sum = unit_diagonal ? x[row] : conj(a[row + (row * lda)]) * x[row];

            for (int inner = row + 1; inner < n; ++inner) {
                sum += conj(a[inner + (row * lda)]) * x[inner];
            }

            x[row] = sum;
        }
        return;
    }

    if (upper) {
        for (int row = 0; row < n; ++row) {
            double _Complex sum = unit_diagonal ? x[row] : a[row + (row * lda)] * x[row];

            for (int inner = row + 1; inner < n; ++inner) {
                sum += a[row + (inner * lda)] * x[inner];
            }

            x[row] = sum;
        }
        return;
    }

    for (int row = n - 1; row >= 0; --row) {
        double _Complex sum = unit_diagonal ? x[row] : a[row + (row * lda)] * x[row];

        for (int inner = 0; inner < row; ++inner) {
            sum += a[row + (inner * lda)] * x[inner];
        }

        x[row] = sum;
    }
}

LAPACK_AUX FBR_EXPORT void zlahrd_(int *n, int *k, int *nb, double _Complex *a, int *lda, double _Complex *tau,
                                   double _Complex *t, int *ldt, double _Complex *y, int *ldy) {
    int one = 1;
    double _Complex negative_one = zlahrd_make_complex(-1.0, 0.0);
    double _Complex positive_one = zlahrd_make_complex(1.0, 0.0);
    double _Complex zero = zlahrd_make_complex(0.0, 0.0);
    char no_trans = 'N';
    char conjugate_transpose = 'C';
    char lower = 'L';
    char upper = 'U';
    char unit = 'U';
    char non_unit = 'N';
    int n_val;
    int k_val;
    int nb_val;
    int lda_val;
    int ldt_val;
    int ldy_val;
    double _Complex ei = zlahrd_make_complex(0.0, 0.0);

    if (!n || !k || !nb || !lda || !ldt || !ldy) {
        return;
    }

    n_val = *n;
    k_val = *k;
    nb_val = *nb;
    lda_val = *lda;
    ldt_val = *ldt;
    ldy_val = *ldy;

    if (n_val <= 1 || nb_val <= 0 || k_val < 0 || k_val > n_val || lda_val < ((n_val > 0) ? n_val : 1) ||
        ldt_val < ((nb_val > 0) ? nb_val : 1) || ldy_val < ((n_val > 0) ? n_val : 1)) {
        return;
    }

    for (int column = 0; column < nb_val; ++column) {
        double _Complex *workspace = &t[(nb_val - 1) * ldt_val];

        if (column > 0) {
            int previous_count = column;
            int previous_row = k_val + column - 1;
            int lower_rows = n_val - k_val - column;

            zlahrd_conjugate_vector(previous_count, &a[previous_row], lda_val);
            zlahrd_gemv(no_trans, n_val, previous_count, negative_one, y, ldy_val, &a[previous_row], lda_val,
                        positive_one, &a[column * lda_val], one);
            zlahrd_conjugate_vector(previous_count, &a[previous_row], lda_val);

            zlahrd_copy_vector(previous_count, &a[k_val + (column * lda_val)], one, workspace, one);
            zlahrd_trmv(lower, conjugate_transpose, unit, previous_count, &a[k_val], lda_val, workspace);

            if (lower_rows > 0) {
                zlahrd_gemv(conjugate_transpose, lower_rows, previous_count, positive_one, &a[k_val + column], lda_val,
                            &a[k_val + column + (column * lda_val)], one, positive_one, workspace, one);
            }

            zlahrd_trmv(upper, conjugate_transpose, non_unit, previous_count, t, ldt_val, workspace);

            if (lower_rows > 0) {
                zlahrd_gemv(no_trans, lower_rows, previous_count, negative_one, &a[k_val + column], lda_val, workspace,
                            one, positive_one, &a[k_val + column + (column * lda_val)], one);
            }

            zlahrd_trmv(lower, no_trans, unit, previous_count, &a[k_val], lda_val, workspace);
            zlahrd_axpy(previous_count, negative_one, workspace, one, &a[k_val + (column * lda_val)], one);

            a[(k_val + column - 1) + ((column - 1) * lda_val)] = ei;
        }

        {
            int reflector_size = n_val - k_val - column;
            int alpha_row = k_val + column;
            int tail_row = alpha_row + 1;
            int trailing_columns = n_val - k_val - column;

            if (reflector_size <= 0 || alpha_row >= n_val) {
                tau[column] = zlahrd_make_complex(0.0, 0.0);
                for (int row = 0; row < n_val; ++row) {
                    y[row + (column * ldy_val)] = zlahrd_make_complex(0.0, 0.0);
                }
                for (int row = 0; row <= column; ++row) {
                    t[row + (column * ldt_val)] = zlahrd_make_complex(0.0, 0.0);
                }
                continue;
            }

            ei = a[alpha_row + (column * lda_val)];
            zlarfg_(&reflector_size, &ei,
                    (tail_row < n_val) ? &a[tail_row + (column * lda_val)] : &a[alpha_row + (column * lda_val)], &one,
                    &tau[column]);
            a[alpha_row + (column * lda_val)] = zlahrd_make_complex(1.0, 0.0);

            zlahrd_gemv(no_trans, n_val, trailing_columns, positive_one, &a[(column + 1) * lda_val], lda_val,
                        &a[alpha_row + (column * lda_val)], one, zero, &y[column * ldy_val], one);

            if (column > 0) {
                zlahrd_gemv(conjugate_transpose, trailing_columns, column, positive_one, &a[k_val + column], lda_val,
                            &a[alpha_row + (column * lda_val)], one, zero, &t[column * ldt_val], one);
                zlahrd_gemv(no_trans, n_val, column, negative_one, y, ldy_val, &t[column * ldt_val], one, positive_one,
                            &y[column * ldy_val], one);
            }

            zlahrd_scale_vector(n_val, tau[column], &y[column * ldy_val], one);

            if (column > 0) {
                double _Complex negative_tau = -tau[column];

                zlahrd_scale_vector(column, negative_tau, &t[column * ldt_val], one);
                zlahrd_trmv(upper, no_trans, non_unit, column, t, ldt_val, &t[column * ldt_val]);
            }

            t[column + (column * ldt_val)] = tau[column];
        }
    }

    if (k_val + nb_val - 1 < n_val) {
        a[(k_val + nb_val - 1) + ((nb_val - 1) * lda_val)] = ei;
    }
}
