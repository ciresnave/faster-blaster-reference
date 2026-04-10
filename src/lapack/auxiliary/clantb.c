/* clantb - complex single triangular band matrix norm */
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

static int fb_band_index(int upper, int k, int row, int col) {
    return upper ? (k + row - col) : (row - col);
}

LAPACK_AUX FBR_EXPORT float clantb_(char *norm, char *uplo, char *diag, int *n, int *k, float _Complex *ab, int *ldab,
                                    float *rwork) {
    int i;
    int j;
    int nn;
    int kd;
    int ldabv;
    int upper;
    int unit;
    char norm_type;
    float value;
    float sum;

    (void)rwork;

    nn = *n;
    kd = *k;
    ldabv = *ldab;

    if (nn == 0) {
        return 0.0F;
    }

    upper = (fb_ascii_upper(uplo[0]) == 'U');
    unit = (fb_ascii_upper(diag[0]) == 'U');
    norm_type = fb_ascii_upper(norm[0]);
    value = unit ? 1.0F : 0.0F;

    if (norm_type == 'M') {
        for (j = 0; j < nn; ++j) {
            int row_start = upper ? fb_max_int(0, j - kd) : j;
            int row_end = upper ? j : fb_min_int(nn - 1, j + kd);

            for (i = row_start; i <= row_end; ++i) {
                float mag;

                if (unit && i == j) {
                    continue;
                }

                mag = cabsf(ab[fb_band_index(upper, kd, i, j) + (j * ldabv)]);
                if (mag > value) {
                    value = mag;
                }
            }
        }

        return value;
    }

    if (norm_type == '1' || norm_type == 'O') {
        for (j = 0; j < nn; ++j) {
            int row_start = upper ? fb_max_int(0, j - kd) : j;
            int row_end = upper ? j : fb_min_int(nn - 1, j + kd);

            sum = 0.0F;
            for (i = row_start; i <= row_end; ++i) {
                if (unit && i == j) {
                    sum += 1.0F;
                } else {
                    sum += cabsf(ab[fb_band_index(upper, kd, i, j) + (j * ldabv)]);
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
            int col_start = upper ? i : fb_max_int(0, i - kd);
            int col_end = upper ? fb_min_int(nn - 1, i + kd) : i;

            sum = 0.0F;
            for (j = col_start; j <= col_end; ++j) {
                if (unit && i == j) {
                    sum += 1.0F;
                } else {
                    sum += cabsf(ab[fb_band_index(upper, kd, i, j) + (j * ldabv)]);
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
        int row_start = upper ? fb_max_int(0, j - kd) : j;
        int row_end = upper ? j : fb_min_int(nn - 1, j + kd);

        for (i = row_start; i <= row_end; ++i) {
            float mag;

            if (unit && i == j) {
                continue;
            }

            mag = cabsf(ab[fb_band_index(upper, kd, i, j) + (j * ldabv)]);
            sum += mag * mag;
        }
    }

    return sqrtf(sum);
}
