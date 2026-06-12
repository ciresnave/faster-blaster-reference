/* slannb - Norm of symmetric banded matrix */
#include <blas_reference.h>

static char fb_ascii_upper(char ch) {
    if (ch >= 'a' && ch <= 'z') {
        return (char)(ch - ('a' - 'A'));
    }
    return ch;
}

LAPACK_AUX FBR_EXPORT float slannb_(char *norm, int *n, int *k, float *ab, int *ldab, float *work) {
    int nn = *n;
    int kk = *k;
    int ldabv = *ldab;
    char norm_ch = fb_ascii_upper(*norm);
    float value = 0.0F;

    if (nn <= 0) {
        return 0.0F;
    }

    if (norm_ch == 'M') {
        for (int col = 0; col < nn; ++col) {
            int row_end = (col + kk < nn - 1) ? col + kk : nn - 1;
            for (int row = col; row <= row_end; ++row) {
                int band_index = (row - col) + (col * ldabv);
                float temp = fabsf(ab[band_index]);
                if (temp > value) {
                    value = temp;
                }
            }
        }
    } else if (norm_ch == '1' || norm_ch == 'O' || norm_ch == 'I') {
        for (int i = 0; i < nn; ++i) {
            work[i] = 0.0F;
        }

        for (int col = 0; col < nn; ++col) {
            int row_end = (col + kk < nn - 1) ? col + kk : nn - 1;
            for (int row = col; row <= row_end; ++row) {
                int band_index = (row - col) + (col * ldabv);
                float temp = fabsf(ab[band_index]);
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
        float scale = 0.0F;
        float sumsq = 1.0F;

        for (int col = 0; col < nn; ++col) {
            int row_end = (col + kk < nn - 1) ? col + kk : nn - 1;
            for (int row = col; row <= row_end; ++row) {
                int band_index = (row - col) + (col * ldabv);
                float absa = fabsf(ab[band_index]);
                if (absa != 0.0F) {
                    float weight = (row == col) ? 1.0F : 2.0F;
                    if (scale < absa) {
                        float ratio = scale / absa;
                        sumsq = weight + (sumsq * ratio * ratio);
                        scale = absa;
                    } else {
                        float ratio = absa / scale;
                        sumsq += weight * ratio * ratio;
                    }
                }
            }
        }

        value = (scale == 0.0F) ? 0.0F : scale * sqrtf(sumsq);
    }

    return value;
}
