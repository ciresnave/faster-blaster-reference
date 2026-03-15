/* clangb - complex single general matrix norm (simplified: no band widths, treated as dense) */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT double clangb_(char *norm, char *uplo, int *n, float _Complex *a, int *lda) {
    int nn = *n, ld = *lda;
    double value = 0.0;
    (void)uplo;

    if (nn == 0) {
        return 0.0;
    }

    if (*norm == 'M' || *norm == 'm') {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < nn; i++) {
                double mag = cabsf(a[i + j * ld]);
                if (mag > value) { value = mag; }
            }
        }
    } else if (*norm == 'O' || *norm == 'o' || *norm == '1') {
        for (int j = 0; j < nn; j++) {
            double colsum = 0.0;
            for (int i = 0; i < nn; i++) { colsum += cabsf(a[i + j * ld]); }
            if (colsum > value) { value = colsum; }
        }
    } else if (*norm == 'I' || *norm == 'i') {
        for (int i = 0; i < nn; i++) {
            double rowsum = 0.0;
            for (int j = 0; j < nn; j++) { rowsum += cabsf(a[i + j * ld]); }
            if (rowsum > value) { value = rowsum; }
        }
    } else if (*norm == 'F' || *norm == 'f' || *norm == 'E' || *norm == 'e') {
        double scale = 0.0, sumsq = 1.0;
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < nn; i++) {
                float re = crealf(a[i + j * ld]);
                float im = cimagf(a[i + j * ld]);
                double av = sqrt((double)re*re + (double)im*im);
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

/* clangb: no-underscore C alias */
LAPACK_AUX FBR_EXPORT double clangb(char *norm, char *uplo, int *n, float _Complex *a, int *lda) {
    return clangb_(norm, uplo, n, a, lda);
}
