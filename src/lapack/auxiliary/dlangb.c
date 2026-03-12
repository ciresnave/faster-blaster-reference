/* dlangb - double precision general matrix norm (simplified: no band widths, treated as dense) */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT double dlangb_(char *norm, char *uplo, int *n, double *a, int *lda) {
    int nn = *n, ld = *lda;
    double value = 0.0;
    (void)uplo;

    if (nn == 0) {
        return 0.0;
    }

    if (*norm == 'M' || *norm == 'm') {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < nn; i++) {
                double mag = fabs(a[i + j * ld]);
                if (mag > value) { value = mag; }
            }
        }
    } else if (*norm == 'O' || *norm == 'o' || *norm == '1') {
        for (int j = 0; j < nn; j++) {
            double colsum = 0.0;
            for (int i = 0; i < nn; i++) { colsum += fabs(a[i + j * ld]); }
            if (colsum > value) { value = colsum; }
        }
    } else if (*norm == 'I' || *norm == 'i') {
        for (int i = 0; i < nn; i++) {
            double rowsum = 0.0;
            for (int j = 0; j < nn; j++) { rowsum += fabs(a[i + j * ld]); }
            if (rowsum > value) { value = rowsum; }
        }
    } else if (*norm == 'F' || *norm == 'f' || *norm == 'E' || *norm == 'e') {
        double scale = 0.0, sumsq = 1.0;
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < nn; i++) {
                double av = fabs(a[i + j * ld]);
                if (av != 0.0) {
                    if (scale < av) { sumsq = 1.0 + sumsq*(scale/av)*(scale/av); scale = av; }
                    else            { sumsq += (av/scale)*(av/scale); }
                }
            }
        }
        value = scale * sqrt(sumsq);
    }

    return value;
}

/* dlangb: no-underscore C alias */
LAPACK_AUX FBR_EXPORT double dlangb(char *norm, char *uplo, int *n, double *a, int *lda) {
    return dlangb_(norm, uplo, n, a, lda);
}
