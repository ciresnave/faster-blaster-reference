/* slanth - Norm of Hessenberg matrix */
#include <blas_reference.h>

static char fb_ascii_upper(char ch) {
    if (ch >= 'a' && ch <= 'z') {
        return (char)(ch - ('a' - 'A'));
    }
    return ch;
}

LAPACK_AUX FBR_EXPORT float slanth_(char *norm, int *n, float *a, int *lda, float *work) {
    int nn = *n;
    int lda_val = *lda;
    char norm_ch = fb_ascii_upper(*norm);
    float value = 0.0F;

    if (nn <= 0) {
        return 0.0F;
    }

    if (norm_ch == 'M') {
        for (int col = 0; col < nn; ++col) {
            int row_end = (col + 1 < nn) ? col + 1 : nn - 1;
            for (int row = 0; row <= row_end; ++row) {
                int element_index = row + (col * lda_val);
                float absval = fabsf(a[element_index]);
                if (absval > value) {
                    value = absval;
                }
            }
        }
    } else if (norm_ch == '1' || norm_ch == 'O') {
        for (int col = 0; col < nn; ++col) {
            float col_sum = 0.0F;
            int row_end = (col + 1 < nn) ? col + 1 : nn - 1;
            for (int row = 0; row <= row_end; ++row) {
                int element_index = row + (col * lda_val);
                col_sum += fabsf(a[element_index]);
            }
            if (col_sum > value) {
                value = col_sum;
            }
        }
    } else if (norm_ch == 'I') {
        for (int row = 0; row < nn; ++row) {
            work[row] = 0.0F;
        }

        for (int col = 0; col < nn; ++col) {
            int row_end = (col + 1 < nn) ? col + 1 : nn - 1;
            for (int row = 0; row <= row_end; ++row) {
                int element_index = row + (col * lda_val);
                work[row] += fabsf(a[element_index]);
            }
        }

        for (int row = 0; row < nn; ++row) {
            if (work[row] > value) {
                value = work[row];
            }
        }
    } else if (norm_ch == 'F' || norm_ch == 'E') {
        float scale = 0.0F;
        float sumsq = 1.0F;

        for (int col = 0; col < nn; ++col) {
            int row_end = (col + 1 < nn) ? col + 1 : nn - 1;
            for (int row = 0; row <= row_end; ++row) {
                int element_index = row + (col * lda_val);
                float absval = fabsf(a[element_index]);
                if (absval != 0.0F) {
                    if (scale < absval) {
                        float ratio = scale / absval;
                        sumsq = 1.0F + (sumsq * ratio * ratio);
                        scale = absval;
                    } else {
                        float ratio = absval / scale;
                        sumsq += ratio * ratio;
                    }
                }
            }
        }

        value = (scale == 0.0F) ? 0.0F : scale * sqrtf(sumsq);
    }

    return value;
}
