#include <blas_reference.h>

static void zlapmt_swap_columns(int row_count, double _Complex *x, int ldx, int left, int right) {
    for (int row = 0; row < row_count; ++row) {
        double _Complex temp = x[row + (left * ldx)];
        x[row + (left * ldx)] = x[row + (right * ldx)];
        x[row + (right * ldx)] = temp;
    }
}

LAPACK_AUX FBR_EXPORT void zlapmt_(int *forwrd, int *m, int *n, double _Complex *x, int *ldx, int *k) {
    int row_count = *m;
    int column_count = *n;
    int leading_dim = *ldx;

    if (column_count <= 1) {
        return;
    }

    for (int column = 0; column < column_count; ++column) {
        k[column] = -k[column];
    }

    if (*forwrd) {
        for (int column = 0; column < column_count; ++column) {
            if (k[column] > 0) {
                continue;
            }

            int current = column;
            k[current] = -k[current];
            int next = k[current] - 1;

            while (k[next] <= 0) {
                zlapmt_swap_columns(row_count, x, leading_dim, current, next);
                k[next] = -k[next];
                current = next;
                next = k[next] - 1;
            }
        }
    } else {
        for (int column = 0; column < column_count; ++column) {
            if (k[column] > 0) {
                continue;
            }

            k[column] = -k[column];
            int current = k[column] - 1;

            while (current != column) {
                zlapmt_swap_columns(row_count, x, leading_dim, column, current);
                k[current] = -k[current];
                current = k[current] - 1;
            }
        }
    }
}
