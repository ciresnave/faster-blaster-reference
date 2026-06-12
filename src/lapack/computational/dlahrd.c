/* dlahrd */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"

static void dlahrd_copy_vector(int count, const double *src, int inc_src, double *dst, int inc_dst) {
    for (int index = 0; index < count; ++index) {
        dst[index * inc_dst] = src[index * inc_src];
    }
}

static void dlahrd_axpy(int count, double alpha, const double *x, int incx, double *y, int incy) {
    for (int index = 0; index < count; ++index) {
        y[index * incy] += alpha * x[index * incx];
    }
}

static void dlahrd_scale_vector(int count, double alpha, double *x, int incx) {
    for (int index = 0; index < count; ++index) {
        x[index * incx] *= alpha;
    }
}

static void dlahrd_trmv(char uplo, char trans, char diag, int n, const double *a, int lda, double *x) {
    const int unit_diagonal = (diag == 'U' || diag == 'u');
    const int transpose = (trans == 'T' || trans == 't');
    const int upper = (uplo == 'U' || uplo == 'u');

    if (transpose) {
        if (upper) {
            for (int row = n - 1; row >= 0; --row) {
                double sum = unit_diagonal ? x[row] : a[row + (row * lda)] * x[row];

                for (int inner = 0; inner < row; ++inner) {
                    sum += a[inner + (row * lda)] * x[inner];
                }

                x[row] = sum;
            }
            return;
        }

        for (int row = 0; row < n; ++row) {
            double sum = unit_diagonal ? x[row] : a[row + (row * lda)] * x[row];

            for (int inner = row + 1; inner < n; ++inner) {
                sum += a[inner + (row * lda)] * x[inner];
            }

            x[row] = sum;
        }
        return;
    }

    if (upper) {
        for (int row = 0; row < n; ++row) {
            double sum = unit_diagonal ? x[row] : a[row + (row * lda)] * x[row];

            for (int inner = row + 1; inner < n; ++inner) {
                sum += a[row + (inner * lda)] * x[inner];
            }

            x[row] = sum;
        }
        return;
    }

    for (int row = n - 1; row >= 0; --row) {
        double sum = unit_diagonal ? x[row] : a[row + (row * lda)] * x[row];

        for (int inner = 0; inner < row; ++inner) {
            sum += a[row + (inner * lda)] * x[inner];
        }

        x[row] = sum;
    }
}

LAPACK_KERNEL FBR_EXPORT void dlahrd_(int *n, int *k, int *nb, double *a, int *lda, double *tau, double *t, int *ldt,
                                      double *y, int *ldy, int *info) {
    int one = 1;
    double negative_one = -1.0;
    double positive_one = 1.0;
    double zero = 0.0;
    char no_trans = 'N';
    char transpose = 'T';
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
    double ei = 0.0;

    if (!info) {
        return;
    }
    if (!n || !k || !nb || !lda || !ldt || !ldy) {
        *info = -1;
        return;
    }

    n_val = *n;
    k_val = *k;
    nb_val = *nb;
    lda_val = *lda;
    ldt_val = *ldt;
    ldy_val = *ldy;

    *info = 0;
    if (n_val < 0) {
        *info = -1;
    } else if (k_val < 0 || k_val > n_val) {
        *info = -2;
    } else if (nb_val < 0) {
        *info = -3;
    } else if (lda_val < ((n_val > 0) ? n_val : 1)) {
        *info = -5;
    } else if (ldt_val < ((nb_val > 0) ? nb_val : 1)) {
        *info = -8;
    } else if (ldy_val < ((n_val > 0) ? n_val : 1)) {
        *info = -10;
    }

    if (*info != 0 || n_val <= 1 || nb_val == 0) {
        return;
    }

    for (int column = 0; column < nb_val; ++column) {
        double *workspace = &t[(nb_val - 1) * ldt_val];

        if (column > 0) {
            int previous_count = column;
            int previous_row = k_val + column - 1;
            int lower_rows = n_val - k_val - column;

            dgemv_(&no_trans, &n_val, &previous_count, &negative_one, y, &ldy_val, &a[previous_row], &lda_val,
                   &positive_one, &a[column * lda_val], &one);

            dlahrd_copy_vector(previous_count, &a[k_val + (column * lda_val)], one, workspace, one);
            dlahrd_trmv(lower, transpose, unit, previous_count, &a[k_val], lda_val, workspace);

            if (lower_rows > 0) {
                dgemv_(&transpose, &lower_rows, &previous_count, &positive_one, &a[k_val + column], &lda_val,
                       &a[k_val + column + (column * lda_val)], &one, &positive_one, workspace, &one);
            }

            dlahrd_trmv(upper, transpose, non_unit, previous_count, t, ldt_val, workspace);

            if (lower_rows > 0) {
                dgemv_(&no_trans, &lower_rows, &previous_count, &negative_one, &a[k_val + column], &lda_val, workspace,
                       &one, &positive_one, &a[k_val + column + (column * lda_val)], &one);
            }

            dlahrd_trmv(lower, no_trans, unit, previous_count, &a[k_val], lda_val, workspace);
            dlahrd_axpy(previous_count, negative_one, workspace, one, &a[k_val + (column * lda_val)], one);

            a[(k_val + column - 1) + ((column - 1) * lda_val)] = ei;
        }

        {
            int reflector_size = n_val - k_val - column;
            int alpha_row = k_val + column;
            int tail_row = alpha_row + 1;
            int trailing_columns = n_val - k_val - column;

            if (reflector_size <= 0 || alpha_row >= n_val) {
                tau[column] = 0.0;
                for (int row = 0; row < n_val; ++row) {
                    y[row + (column * ldy_val)] = 0.0;
                }
                for (int row = 0; row <= column; ++row) {
                    t[row + (column * ldt_val)] = 0.0;
                }
                continue;
            }

            dlarfg_(&reflector_size, &a[alpha_row + (column * lda_val)],
                    (tail_row < n_val) ? &a[tail_row + (column * lda_val)] : &a[alpha_row + (column * lda_val)], &one,
                    &tau[column]);
            ei = a[alpha_row + (column * lda_val)];
            a[alpha_row + (column * lda_val)] = 1.0;

            dgemv_(&no_trans, &n_val, &trailing_columns, &positive_one, &a[(column + 1) * lda_val], &lda_val,
                   &a[alpha_row + (column * lda_val)], &one, &zero, &y[column * ldy_val], &one);

            if (column > 0) {
                dgemv_(&transpose, &trailing_columns, &column, &positive_one, &a[k_val + column], &lda_val,
                       &a[alpha_row + (column * lda_val)], &one, &zero, &t[column * ldt_val], &one);
                dgemv_(&no_trans, &n_val, &column, &negative_one, y, &ldy_val, &t[column * ldt_val], &one,
                       &positive_one, &y[column * ldy_val], &one);
            }

            dlahrd_scale_vector(n_val, tau[column], &y[column * ldy_val], one);

            if (column > 0) {
                double negative_tau = -tau[column];

                dlahrd_scale_vector(column, negative_tau, &t[column * ldt_val], one);
                dlahrd_trmv(upper, no_trans, non_unit, column, t, ldt_val, &t[column * ldt_val]);
            }

            t[column + (column * ldt_val)] = tau[column];
        }
    }

    if (k_val + nb_val - 1 < n_val) {
        a[(k_val + nb_val - 1) + ((nb_val - 1) * lda_val)] = ei;
    }
}
