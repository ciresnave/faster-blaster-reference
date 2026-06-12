/* dlanth - Double precision Hessenberg matrix norm */
#include <blas_reference.h>

static char fb_ascii_upper(char ch) {
    if (ch >= 'a' && ch <= 'z') {
        return (char)(ch - ('a' - 'A'));
    }
    return ch;
}

LAPACK_AUX FBR_EXPORT double dlanth_(char *norm, int *n, double *a, int *lda, double *work) {
    int nn = *n;
    int lda_val = *lda;
    char norm_ch = fb_ascii_upper(*norm);
    double value = 0.0;

    if (nn <= 0) {
        return 0.0;
    }

    if (norm_ch == 'M') {
        for (int col = 0; col < nn; ++col) {
            int row_end = (col + 1 < nn) ? col + 1 : nn - 1;
            for (int row = 0; row <= row_end; ++row) {
                int element_index = row + (col * lda_val);
                double absval = fabs(a[element_index]);
                if (absval > value) {
                    value = absval;
                }
            }
        }
    } else if (norm_ch == '1' || norm_ch == 'O') {
        for (int col = 0; col < nn; ++col) {
            double col_sum = 0.0;
            int row_end = (col + 1 < nn) ? col + 1 : nn - 1;
            for (int row = 0; row <= row_end; ++row) {
                int element_index = row + (col * lda_val);
                col_sum += fabs(a[element_index]);
            }
            if (col_sum > value) {
                value = col_sum;
            }
        }
    } else if (norm_ch == 'I') {
        for (int row = 0; row < nn; ++row) {
            work[row] = 0.0;
        }

        for (int col = 0; col < nn; ++col) {
            int row_end = (col + 1 < nn) ? col + 1 : nn - 1;
            for (int row = 0; row <= row_end; ++row) {
                int element_index = row + (col * lda_val);
                work[row] += fabs(a[element_index]);
            }
        }

        for (int row = 0; row < nn; ++row) {
            if (work[row] > value) {
                value = work[row];
            }
        }
    } else if (norm_ch == 'F' || norm_ch == 'E') {
        double scale = 0.0;
        double sumsq = 1.0;

        for (int col = 0; col < nn; ++col) {
            int row_end = (col + 1 < nn) ? col + 1 : nn - 1;
            for (int row = 0; row <= row_end; ++row) {
                int element_index = row + (col * lda_val);
                double absval = fabs(a[element_index]);
                if (absval != 0.0) {
                    if (scale < absval) {
                        double ratio = scale / absval;
                        sumsq = 1.0 + (sumsq * ratio * ratio);
                        scale = absval;
                    } else {
                        double ratio = absval / scale;
                        sumsq += ratio * ratio;
                    }
                }
            }
        }

        value = (scale == 0.0) ? 0.0 : scale * sqrt(sumsq);
    }

    return value;
}
