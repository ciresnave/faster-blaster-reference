/* slantd - Norm of diagonal matrix */
#include <blas_reference.h>

static char fb_ascii_upper(char ch) {
    if (ch >= 'a' && ch <= 'z') {
        return (char)(ch - ('a' - 'A'));
    }
    return ch;
}

LAPACK_AUX FBR_EXPORT float slantd_(char *norm, int *n, float *d) {
    int nn = *n;
    char norm_ch = fb_ascii_upper(*norm);
    float nrmval = 0.0F;

    if (nn <= 0) {
        return 0.0F;
    }

    if (norm_ch == 'M' || norm_ch == '1' || norm_ch == 'O' || norm_ch == 'I') {
        for (int i = 0; i < nn; ++i) {
            float absval = fabsf(d[i]);
            if (absval > nrmval) {
                nrmval = absval;
            }
        }
    } else if (norm_ch == 'F' || norm_ch == 'E') {
        float scale = 0.0F;
        float sumsq = 1.0F;
        for (int i = 0; i < nn; ++i) {
            float absval = fabsf(d[i]);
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
        nrmval = (scale == 0.0F) ? 0.0F : scale * sqrtf(sumsq);
    }

    return nrmval;
}
