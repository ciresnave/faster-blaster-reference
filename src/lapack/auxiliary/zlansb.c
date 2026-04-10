/* zlansb — Compute the norm of a symmetric banded matrix (complex double) */
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX FBR_EXPORT double zlansb_(char *norm, char *uplo, int *n, int *k, double _Complex *ab, int *ldab,
                                     double *work) {
    int nn = *n;
    int kk = *k;
    int ldabv = *ldab;
    double value = 0.0;

    if (nn == 0) {
        return 0.0;
    }

    if (*norm == 'M' || *norm == 'm') {
        if (*uplo == 'U' || *uplo == 'u') {
            for (int j = 0; j < nn; j++) {
                int i0 = (j - kk > 0) ? j - kk : 0;
                for (int i = i0; i <= j; i++) {
                    double temp = cabs(ab[(kk + i - j) + j * ldabv]);
                    if (temp > value) {
                        value = temp;
                    }
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                int i1 = (j + kk < nn - 1) ? j + kk : nn - 1;
                for (int i = j; i <= i1; i++) {
                    double temp = cabs(ab[(i - j) + j * ldabv]);
                    if (temp > value) {
                        value = temp;
                    }
                }
            }
        }
    } else if (*norm == '1' || *norm == 'O' || *norm == 'o' || *norm == 'I' || *norm == 'i') {
        for (int i = 0; i < nn; i++) {
            work[i] = 0.0;
        }

        if (*uplo == 'U' || *uplo == 'u') {
            for (int j = 0; j < nn; j++) {
                int i0 = (j - kk > 0) ? j - kk : 0;
                for (int i = i0; i <= j; i++) {
                    double temp = cabs(ab[(kk + i - j) + j * ldabv]);
                    work[j] += temp;
                    if (i != j) {
                        work[i] += temp;
                    }
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                int i1 = (j + kk < nn - 1) ? j + kk : nn - 1;
                for (int i = j; i <= i1; i++) {
                    double temp = cabs(ab[(i - j) + j * ldabv]);
                    work[j] += temp;
                    if (i != j) {
                        work[i] += temp;
                    }
                }
            }
        }

        for (int i = 0; i < nn; i++) {
            if (work[i] > value) {
                value = work[i];
            }
        }
    } else {
        double scale = 0.0;
        double sumsq = 1.0;

        if (*uplo == 'U' || *uplo == 'u') {
            for (int j = 0; j < nn; j++) {
                int i0 = (j - kk > 0) ? j - kk : 0;
                for (int i = i0; i <= j; i++) {
                    double absa = cabs(ab[(kk + i - j) + j * ldabv]);
                    if (absa > 0.0) {
                        double weight = (i == j) ? 1.0 : 2.0;
                        if (scale < absa) {
                            sumsq = weight + sumsq * (scale / absa) * (scale / absa);
                            scale = absa;
                        } else {
                            sumsq += weight * (absa / scale) * (absa / scale);
                        }
                    }
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                int i1 = (j + kk < nn - 1) ? j + kk : nn - 1;
                for (int i = j; i <= i1; i++) {
                    double absa = cabs(ab[(i - j) + j * ldabv]);
                    if (absa > 0.0) {
                        double weight = (i == j) ? 1.0 : 2.0;
                        if (scale < absa) {
                            sumsq = weight + sumsq * (scale / absa) * (scale / absa);
                            scale = absa;
                        } else {
                            sumsq += weight * (absa / scale) * (absa / scale);
                        }
                    }
                }
            }
        }

        value = scale * sqrt(sumsq);
    }

    return value;
}
