/* dlantd - Double precision diagonal matrix norm */
#include <blas_reference.h>

static char fb_ascii_upper(char ch) {
    if (ch >= 'a' && ch <= 'z') {
        return (char)(ch - ('a' - 'A'));
    }
    return ch;
}

LAPACK_AUX FBR_EXPORT double dlantd_(char *norm, int *n, double *d) {
    int nn = *n;
    char norm_ch = fb_ascii_upper(*norm);
    double nrmval = 0.0;

    if (nn <= 0) {
        return 0.0;
    }

    if (norm_ch == 'M' || norm_ch == '1' || norm_ch == 'O' || norm_ch == 'I') {
        for (int i = 0; i < nn; ++i) {
            double absval = fabs(d[i]);
            if (absval > nrmval) {
                nrmval = absval;
            }
        }
    } else if (norm_ch == 'F' || norm_ch == 'E') {
        double scale = 0.0;
        double sumsq = 1.0;
        for (int i = 0; i < nn; ++i) {
            double absval = fabs(d[i]);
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
        nrmval = (scale == 0.0) ? 0.0 : scale * sqrt(sumsq);
    }

    return nrmval;
}
