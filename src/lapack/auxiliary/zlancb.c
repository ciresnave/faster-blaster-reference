#include <blas_reference.h>
/* zlancb - Compute norm of double_complex column band matrix */
LAPACK_AUX FBR_EXPORT double zlancb_(const char *norm, const int *m, const int *n, const int *k, const double *ab, const int *ldab,
                          double *work) {
    if (!ab) {
        return 0.0;
    }
    if (*m <= 0 || *n <= 0) {
        return 0.0;
    }
    int mm = *m;
    int nn = *n;
    int kk = *k;
    int ldabb = *ldab;
    char nrm = (char)toupper((unsigned char)*norm);
    double value = 0.0;

    (void)work;
    if (nrm == 'M') { // Max absolute value
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i <= kk && i < mm; i++) {
                int idx = 2 * (i + j * ldabb);
                double ar = ab[idx];
                double ai = ab[idx + 1];
                double mag = sqrt(ar * ar + ai * ai);
                if (mag > value) {
                    value = mag;
                }
            }
        }
    } else if (nrm == '1' || nrm == 'O' || nrm == 'I') { // 1/infinity norm approximation for stored band data
        for (int j = 0; j < nn; j++) {
            double sum = 0.0;
            for (int i = 0; i <= kk && i < mm; i++) {
                int idx = 2 * (i + j * ldabb);
                double ar = ab[idx];
                double ai = ab[idx + 1];
                sum += sqrt(ar * ar + ai * ai);
            }
            if (sum > value) {
                value = sum;
            }
        }
    } else if (nrm == 'F' || nrm == 'E') { // Frobenius norm
        double scale = 0.0;
        double sumsq = 1.0;
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i <= kk && i < mm; i++) {
                int idx = 2 * (i + j * ldabb);
                double ar = ab[idx];
                double ai = ab[idx + 1];
                if (ar != 0.0) {
                    double absxi = fabs(ar);
                    if (scale < absxi) {
                        sumsq = 1.0 + sumsq * (scale / absxi) * (scale / absxi);
                        scale = absxi;
                    } else {
                        sumsq += (absxi / scale) * (absxi / scale);
                    }
                }
                if (ai != 0.0) {
                    double absxi = fabs(ai);
                    if (scale < absxi) {
                        sumsq = 1.0 + sumsq * (scale / absxi) * (scale / absxi);
                        scale = absxi;
                    } else {
                        sumsq += (absxi / scale) * (absxi / scale);
                    }
                }
            }
        }
        value = scale * sqrt(sumsq);
    }
    return value;
}

