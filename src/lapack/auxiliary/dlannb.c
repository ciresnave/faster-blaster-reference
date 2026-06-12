/* dlannb - Double precision symmetric banded norm */
#include <blas_reference.h>

static char fb_ascii_upper(char ch) {
    if (ch >= 'a' && ch <= 'z') {
        return (char)(ch - ('a' - 'A'));
    }
    return ch;
}

LAPACK_AUX FBR_EXPORT double dlannb_(char *norm, int *n, int *k, double *ab, int *ldab, double *work) {
    int nn = *n;
    int kk = *k;
    int ldabv = *ldab;
    char norm_ch = fb_ascii_upper(*norm);
    double value = 0.0;

    if (nn <= 0) {
        return 0.0;
    }

    if (norm_ch == 'M') {
        for (int col = 0; col < nn; ++col) {
            int row_end = (col + kk < nn - 1) ? col + kk : nn - 1;
            for (int row = col; row <= row_end; ++row) {
                int band_index = (row - col) + (col * ldabv);
                double temp = fabs(ab[band_index]);
                if (temp > value) {
                    value = temp;
                }
            }
        }
    } else if (norm_ch == '1' || norm_ch == 'O' || norm_ch == 'I') {
        for (int i = 0; i < nn; ++i) {
            work[i] = 0.0;
        }

        for (int col = 0; col < nn; ++col) {
            int row_end = (col + kk < nn - 1) ? col + kk : nn - 1;
            for (int row = col; row <= row_end; ++row) {
                int band_index = (row - col) + (col * ldabv);
                double temp = fabs(ab[band_index]);
                work[col] += temp;
                if (row != col) {
                    work[row] += temp;
                }
            }
        }

        for (int i = 0; i < nn; ++i) {
            if (work[i] > value) {
                value = work[i];
            }
        }
    } else if (norm_ch == 'F' || norm_ch == 'E') {
        double scale = 0.0;
        double sumsq = 1.0;

        for (int col = 0; col < nn; ++col) {
            int row_end = (col + kk < nn - 1) ? col + kk : nn - 1;
            for (int row = col; row <= row_end; ++row) {
                int band_index = (row - col) + (col * ldabv);
                double absa = fabs(ab[band_index]);
                if (absa != 0.0) {
                    double weight = (row == col) ? 1.0 : 2.0;
                    if (scale < absa) {
                        double ratio = scale / absa;
                        sumsq = weight + (sumsq * ratio * ratio);
                        scale = absa;
                    } else {
                        double ratio = absa / scale;
                        sumsq += weight * ratio * ratio;
                    }
                }
            }
        }

        value = (scale == 0.0) ? 0.0 : scale * sqrt(sumsq);
    }

    return value;
}
