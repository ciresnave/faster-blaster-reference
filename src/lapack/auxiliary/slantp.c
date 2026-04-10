/* slantp - single precision triangular packed matrix norm */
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

static int fb_max_int(int left, int right) {
    return (left > right) ? left : right;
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

LAPACK_AUX FBR_EXPORT float slantp_(char *norm, char *uplo, char *diag, int *n, float *ap, float *work) {
    int i;
    int j;
    int nn;
    int upper;
    int unit;
    char norm_type;
    float value;
    float sum;

    (void)work;

    nn = *n;
    if (nn == 0) {
        return 0.0F;
    }

    upper = (fb_ascii_upper(uplo[0]) == 'U');
    unit = (fb_ascii_upper(diag[0]) == 'U');
    norm_type = fb_ascii_upper(norm[0]);
    value = unit ? 1.0F : 0.0F;

    if (norm_type == 'M') {
        for (j = 0; j < nn; ++j) {
            int row_start = upper ? 0 : j;
            int row_end = upper ? j : nn - 1;

            for (i = row_start; i <= row_end; ++i) {
                float mag;

                if (unit && i == j) {
                    continue;
                }

                mag = fabsf(ap[fb_packed_index(nn, upper, i, j)]);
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

            sum = 0.0F;
            for (i = row_start; i <= row_end; ++i) {
                if (unit && i == j) {
                    sum += 1.0F;
                } else {
                    sum += fabsf(ap[fb_packed_index(nn, upper, i, j)]);
                }
            }

            if (sum > value) {
                value = sum;
            }
        }

        return value;
    }

    if (norm_type == 'I') {
        value = 0.0F;
        for (i = 0; i < nn; ++i) {
            int col_start = upper ? i : fb_max_int(0, i - (nn - 1));
            int col_end = upper ? fb_min_int(nn - 1, nn - 1) : i;

            if (upper) {
                col_start = i;
                col_end = nn - 1;
            } else {
                col_start = 0;
                col_end = i;
            }

            sum = 0.0F;
            for (j = col_start; j <= col_end; ++j) {
                if (unit && i == j) {
                    sum += 1.0F;
                } else {
                    sum += fabsf(ap[fb_packed_index(nn, upper, i, j)]);
                }
            }

            if (sum > value) {
                value = sum;
            }
        }

        return value;
    }

    sum = unit ? (float)nn : 0.0F;
    for (j = 0; j < nn; ++j) {
        int row_start = upper ? 0 : j;
        int row_end = upper ? j : nn - 1;

        for (i = row_start; i <= row_end; ++i) {
            float mag;

            if (unit && i == j) {
                continue;
            }

            mag = fabsf(ap[fb_packed_index(nn, upper, i, j)]);
            sum += mag * mag;
        }
    }

    return sqrtf(sum);
}