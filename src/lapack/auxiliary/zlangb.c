/* zlangb - complex double general band matrix norm */
#include <blas_reference.h>

static char fb_ascii_upper(char ch) {
    if (ch >= 'a' && ch <= 'z') {
        return (char)(ch - ('a' - 'A'));
    }
    return ch;
}

static int fb_min_int(int left, int right) {
    return (left < right) ? left : right;
}

static int fb_max_int(int left, int right) {
    return (left > right) ? left : right;
}

static int fb_band_index(int ku, int row, int col) {
    return ku + row - col;
}

LAPACK_AUX FBR_EXPORT double zlangb_(char *norm, int *n, int *kl, int *ku, double _Complex *ab, int *ldab,
                                     double *rwork) {
    int nn = *n;
    int lower = *kl;
    int upper = *ku;
    int rows = *ldab;
    char norm_ch = fb_ascii_upper(*norm);
    double value = 0.0;

    (void)rwork;

    if (nn <= 0) {
        return 0.0;
    }

    if (norm_ch == 'M') {
        for (int col = 0; col < nn; ++col) {
            int row_start = fb_max_int(0, col - upper);
            int row_end = fb_min_int(nn - 1, col + lower);
            for (int row = row_start; row <= row_end; ++row) {
                double magnitude = cabs(ab[fb_band_index(upper, row, col) + col * rows]);
                if (magnitude > value) {
                    value = magnitude;
                }
            }
        }
    } else if (norm_ch == '1' || norm_ch == 'O') {
        for (int col = 0; col < nn; ++col) {
            double col_sum = 0.0;
            int row_start = fb_max_int(0, col - upper);
            int row_end = fb_min_int(nn - 1, col + lower);
            for (int row = row_start; row <= row_end; ++row) {
                col_sum += cabs(ab[fb_band_index(upper, row, col) + col * rows]);
            }
            if (col_sum > value) {
                value = col_sum;
            }
        }
    } else if (norm_ch == 'I') {
        for (int row = 0; row < nn; ++row) {
            double row_sum = 0.0;
            int col_start = fb_max_int(0, row - lower);
            int col_end = fb_min_int(nn - 1, row + upper);
            for (int col = col_start; col <= col_end; ++col) {
                row_sum += cabs(ab[fb_band_index(upper, row, col) + col * rows]);
            }
            if (row_sum > value) {
                value = row_sum;
            }
        }
    } else if (norm_ch == 'F' || norm_ch == 'E') {
        double scale = 0.0;
        double sumsq = 1.0;
        for (int col = 0; col < nn; ++col) {
            int row_start = fb_max_int(0, col - upper);
            int row_end = fb_min_int(nn - 1, col + lower);
            for (int row = row_start; row <= row_end; ++row) {
                double magnitude = cabs(ab[fb_band_index(upper, row, col) + col * rows]);
                if (magnitude != 0.0) {
                    if (scale < magnitude) {
                        sumsq = 1.0 + sumsq * (scale / magnitude) * (scale / magnitude);
                        scale = magnitude;
                    } else {
                        sumsq += (magnitude / scale) * (magnitude / scale);
                    }
                }
            }
        }
        value = (scale == 0.0) ? 0.0 : scale * sqrt(sumsq);
    }

    return value;
}
