#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

static float _Complex clahrd_make_complex(float real_part, float imag_part) {
    float _Complex value = 0.0F;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void clahrd_copy_vector(int count, const float _Complex *src, int inc_src, float _Complex *dst, int inc_dst) {
    for (int index = 0; index < count; ++index) {
        dst[index * inc_dst] = src[index * inc_src];
    }
}

static void clahrd_axpy(int count, float _Complex alpha, const float _Complex *x, int incx, float _Complex *y,
                        int incy) {
    for (int index = 0; index < count; ++index) {
        y[index * incy] += alpha * x[index * incx];
    }
}

static void clahrd_scale_vector(int count, float _Complex alpha, float _Complex *x, int incx) {
    for (int index = 0; index < count; ++index) {
        x[index * incx] *= alpha;
    }
}

static void clahrd_conjugate_vector(int count, float _Complex *x, int incx) {
    for (int index = 0; index < count; ++index) {
        x[index * incx] = conjf(x[index * incx]);
    }
}

static void clahrd_gemv(char trans, int m, int n, float _Complex alpha, const float _Complex *a, int lda,
                        const float _Complex *x, int incx, float _Complex beta, float _Complex *y, int incy) {
    if (trans == 'N' || trans == 'n') {
        for (int row = 0; row < m; ++row) {
            float _Complex sum = clahrd_make_complex(0.0F, 0.0F);

            for (int column = 0; column < n; ++column) {
                sum += a[row + (column * lda)] * x[column * incx];
            }

            y[row * incy] = (beta * y[row * incy]) + (alpha * sum);
        }
        return;
    }

    for (int column = 0; column < n; ++column) {
        float _Complex sum = clahrd_make_complex(0.0F, 0.0F);

        for (int row = 0; row < m; ++row) {
            sum += conjf(a[row + (column * lda)]) * x[row * incx];
        }

        y[column * incy] = (beta * y[column * incy]) + (alpha * sum);
    }
}

static void clahrd_trmv(char uplo, char trans, char diag, int n, const float _Complex *a, int lda, float _Complex *x) {
    const int unit_diagonal = (diag == 'U' || diag == 'u');
    const int conjugate_transpose = (trans == 'C' || trans == 'c');
    const int upper = (uplo == 'U' || uplo == 'u');

    if (conjugate_transpose) {
        if (upper) {
            for (int row = n - 1; row >= 0; --row) {
                float _Complex sum = unit_diagonal ? x[row] : conjf(a[row + (row * lda)]) * x[row];

                for (int inner = 0; inner < row; ++inner) {
                    sum += conjf(a[inner + (row * lda)]) * x[inner];
                }

                x[row] = sum;
            }
            return;
        }

        for (int row = 0; row < n; ++row) {
            float _Complex sum = unit_diagonal ? x[row] : conjf(a[row + (row * lda)]) * x[row];

            for (int inner = row + 1; inner < n; ++inner) {
                sum += conjf(a[inner + (row * lda)]) * x[inner];
            }

            x[row] = sum;
        }
        return;
    }

    if (upper) {
        for (int row = 0; row < n; ++row) {
            float _Complex sum = unit_diagonal ? x[row] : a[row + (row * lda)] * x[row];

            for (int inner = row + 1; inner < n; ++inner) {
                sum += a[row + (inner * lda)] * x[inner];
            }

            x[row] = sum;
        }
        return;
    }

    for (int row = n - 1; row >= 0; --row) {
        float _Complex sum = unit_diagonal ? x[row] : a[row + (row * lda)] * x[row];

        for (int inner = 0; inner < row; ++inner) {
            sum += a[row + (inner * lda)] * x[inner];
        }

        x[row] = sum;
    }
}

LAPACK_AUX FBR_EXPORT void clahrd_(int *n, int *k, int *nb, float _Complex *a, int *lda, float _Complex *tau,
                                   float _Complex *t, int *ldt, float _Complex *y, int *ldy) {
    int one = 1;
    float _Complex negative_one = clahrd_make_complex(-1.0F, 0.0F);
    float _Complex positive_one = clahrd_make_complex(1.0F, 0.0F);
    float _Complex zero = clahrd_make_complex(0.0F, 0.0F);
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
    float _Complex ei = clahrd_make_complex(0.0F, 0.0F);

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
        float _Complex *workspace = &t[(nb_val - 1) * ldt_val];

        if (column > 0) {
            int previous_count = column;
            int previous_row = k_val + column - 1;
            int lower_rows = n_val - k_val - column;

            clahrd_conjugate_vector(previous_count, &a[previous_row], lda_val);
            clahrd_gemv(no_trans, n_val, previous_count, negative_one, y, ldy_val, &a[previous_row], lda_val,
                        positive_one, &a[column * lda_val], one);
            clahrd_conjugate_vector(previous_count, &a[previous_row], lda_val);

            clahrd_copy_vector(previous_count, &a[k_val + (column * lda_val)], one, workspace, one);
            clahrd_trmv(lower, conjugate_transpose, unit, previous_count, &a[k_val], lda_val, workspace);

            if (lower_rows > 0) {
                clahrd_gemv(conjugate_transpose, lower_rows, previous_count, positive_one, &a[k_val + column], lda_val,
                            &a[k_val + column + (column * lda_val)], one, positive_one, workspace, one);
            }

            clahrd_trmv(upper, conjugate_transpose, non_unit, previous_count, t, ldt_val, workspace);

            if (lower_rows > 0) {
                clahrd_gemv(no_trans, lower_rows, previous_count, negative_one, &a[k_val + column], lda_val, workspace,
                            one, positive_one, &a[k_val + column + (column * lda_val)], one);
            }

            clahrd_trmv(lower, no_trans, unit, previous_count, &a[k_val], lda_val, workspace);
            clahrd_axpy(previous_count, negative_one, workspace, one, &a[k_val + (column * lda_val)], one);

            a[(k_val + column - 1) + ((column - 1) * lda_val)] = ei;
        }

        {
            int reflector_size = n_val - k_val - column;
            int alpha_row = k_val + column;
            int tail_row = alpha_row + 1;
            int trailing_columns = n_val - k_val - column;

            if (reflector_size <= 0 || alpha_row >= n_val) {
                tau[column] = clahrd_make_complex(0.0F, 0.0F);
                for (int row = 0; row < n_val; ++row) {
                    y[row + (column * ldy_val)] = clahrd_make_complex(0.0F, 0.0F);
                }
                for (int row = 0; row <= column; ++row) {
                    t[row + (column * ldt_val)] = clahrd_make_complex(0.0F, 0.0F);
                }
                continue;
            }

            ei = a[alpha_row + (column * lda_val)];
            clarfg_(&reflector_size, &ei,
                    (tail_row < n_val) ? &a[tail_row + (column * lda_val)] : &a[alpha_row + (column * lda_val)], &one,
                    &tau[column]);
            a[alpha_row + (column * lda_val)] = clahrd_make_complex(1.0F, 0.0F);

            clahrd_gemv(no_trans, n_val, trailing_columns, positive_one, &a[(column + 1) * lda_val], lda_val,
                        &a[alpha_row + (column * lda_val)], one, zero, &y[column * ldy_val], one);

            if (column > 0) {
                clahrd_gemv(conjugate_transpose, trailing_columns, column, positive_one, &a[k_val + column], lda_val,
                            &a[alpha_row + (column * lda_val)], one, zero, &t[column * ldt_val], one);
                clahrd_gemv(no_trans, n_val, column, negative_one, y, ldy_val, &t[column * ldt_val], one, positive_one,
                            &y[column * ldy_val], one);
            }

            clahrd_scale_vector(n_val, tau[column], &y[column * ldy_val], one);

            if (column > 0) {
                float _Complex negative_tau = -tau[column];

                clahrd_scale_vector(column, negative_tau, &t[column * ldt_val], one);
                clahrd_trmv(upper, no_trans, non_unit, column, t, ldt_val, &t[column * ldt_val]);
            }

            t[column + (column * ldt_val)] = tau[column];
        }
    }

    if (k_val + nb_val - 1 < n_val) {
        a[(k_val + nb_val - 1) + ((nb_val - 1) * lda_val)] = ei;
    }
}
