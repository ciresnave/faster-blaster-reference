/* dlantp - double precision triangular packed matrix norm */
#include <blas_reference.h>
#include <math.h>

static char fb_ascii_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - ('a' - 'A'));
    }

    return value;
}

static int fb_min_int(int left, int right) {
    return (left < right) ? left : right;
}

static int fb_packed_col_start(int n, int col, int upper) {
    if (upper) {
        return (col * (col + 1)) / 2;
    }

    return (col * ((2 * n) - col + 1)) / 2;
}

static int fb_packed_index(int n, int upper, int row, int col) {
    int offset = fb_packed_col_start(n, col, upper);
    return upper ? (offset + row) : (offset + row - col);
}

LAPACK_AUX FBR_EXPORT double dlantp_(char *norm, char *uplo, char *diag, int *n, double *ap, double *work) {
    int i;
    int j;
    int nn;
    int upper;
    int unit;
    char norm_type;
    double value;
    double sum;

    (void)work;

    nn = *n;
    if (nn == 0) {
        return 0.0;
    }

    upper = (fb_ascii_upper(uplo[0]) == 'U');
    unit = (fb_ascii_upper(diag[0]) == 'U');
    norm_type = fb_ascii_upper(norm[0]);
    value = unit ? 1.0 : 0.0;

    if (norm_type == 'M') {
        for (j = 0; j < nn; ++j) {
            int row_start = upper ? 0 : j;
            int row_end = upper ? j : nn - 1;

            for (i = row_start; i <= row_end; ++i) {
                double mag;

                if (unit && i == j) {
                    continue;
                }

                mag = fabs(ap[fb_packed_index(nn, upper, i, j)]);
                if (mag > value) {
                    value = mag;
                }
            }
        }

        return value;
    }

    if (norm_type == '1' || norm_type == 'O') {
        for (j = 0; j < nn; ++j) {
            int row_start = upper ? 0 : j;
            int row_end = upper ? j : nn - 1;

            sum = 0.0;
            for (i = row_start; i <= row_end; ++i) {
                if (unit && i == j) {
                    sum += 1.0;
                } else {
                    sum += fabs(ap[fb_packed_index(nn, upper, i, j)]);
                }
            }

            if (sum > value) {
                value = sum;
            }
        }

        return value;
    }

    if (norm_type == 'I') {
        value = 0.0;
        for (i = 0; i < nn; ++i) {
            int col_start = upper ? i : 0;
            int col_end = upper ? nn - 1 : i;

            sum = 0.0;
            for (j = col_start; j <= col_end; ++j) {
                if (unit && i == j) {
                    sum += 1.0;
                } else {
                    sum += fabs(ap[fb_packed_index(nn, upper, i, j)]);
                }
            }

            if (sum > value) {
                value = sum;
            }
        }

        return value;
    }

    sum = unit ? (double)nn : 0.0;
    for (j = 0; j < nn; ++j) {
        int row_start = upper ? 0 : j;
        int row_end = upper ? j : nn - 1;

        for (i = row_start; i <= row_end; ++i) {
            double mag;

            if (unit && i == j) {
                continue;
            }

            mag = fabs(ap[fb_packed_index(nn, upper, i, j)]);
            sum += mag * mag;
        }
    }

    return sqrt(sum);
}
