/* clantb - complex single triangular matrix norm (simplified: treated as dense triangular) */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT double clantb_(char *norm, char *uplo, int *n, float _Complex *a, int *lda) {
    int nn = *n, ld = *lda;
    double value = 0.0;
    int upper = (*uplo == 'U' || *uplo == 'u');

    if (nn == 0) {
        return 0.0;
    }

    if (*norm == 'M' || *norm == 'm') {
        for (int j = 0; j < nn; j++) {
            int imin = upper ? 0 : j;
            int imax = upper ? j : nn - 1;
            for (int i = imin; i <= imax; i++) {
                double mag = cabsf(a[i + j * ld]);
                if (mag > value) { value = mag; }
            }
        }
    } else if (*norm == 'O' || *norm == 'o' || *norm == '1') {
        for (int j = 0; j < nn; j++) {
            int imin = upper ? 0 : j;
            int imax = upper ? j : nn - 1;
            double colsum = 0.0;
            for (int i = imin; i <= imax; i++) { colsum += cabsf(a[i + j * ld]); }
            if (colsum > value) { value = colsum; }
        }
    } else if (*norm == 'I' || *norm == 'i') {
        for (int i = 0; i < nn; i++) {
            int jmin = upper ? i : 0;
            int jmax = upper ? nn - 1 : i;
            double rowsum = 0.0;
            for (int j = jmin; j <= jmax; j++) { rowsum += cabsf(a[i + j * ld]); }
            if (rowsum > value) { value = rowsum; }
        }
    } else if (*norm == 'F' || *norm == 'f' || *norm == 'E' || *norm == 'e') {
        double scale = 0.0, sumsq = 1.0;
        for (int j = 0; j < nn; j++) {
            int imin = upper ? 0 : j;
            int imax = upper ? j : nn - 1;
            for (int i = imin; i <= imax; i++) {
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

/* clantb: no-underscore C alias */
LAPACK_AUX FBR_EXPORT double clantb(char *norm, char *uplo, int *n, float _Complex *a, int *lda) {
    return clantb_(norm, uplo, n, a, lda);
}
