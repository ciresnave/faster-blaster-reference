/* zlansp — Compute the norm of a symmetric packed matrix (complex double) */
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX FBR_EXPORT double zlansp_(char *norm, char *uplo, int *n, double _Complex *ap, double *work) {
    int nn = *n;
    double value = 0.0;

    if (nn == 0) {
        return 0.0;
    }

    if (*norm == 'M' || *norm == 'm') {
        int packed_index = 0;
        if (*uplo == 'U' || *uplo == 'u') {
            for (int j = 0; j < nn; j++) {
                for (int i = 0; i <= j; i++) {
                    double temp = cabs(ap[packed_index++]);
                    if (temp > value) {
                        value = temp;
                    }
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                for (int i = j; i < nn; i++) {
                    double temp = cabs(ap[packed_index++]);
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

        int packed_index = 0;
        if (*uplo == 'U' || *uplo == 'u') {
            for (int j = 0; j < nn; j++) {
                for (int i = 0; i <= j; i++) {
                    double temp = cabs(ap[packed_index++]);
                    work[j] += temp;
                    if (i != j) {
                        work[i] += temp;
                    }
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                for (int i = j; i < nn; i++) {
                    double temp = cabs(ap[packed_index++]);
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
        int packed_index = 0;

        if (*uplo == 'U' || *uplo == 'u') {
            for (int j = 0; j < nn; j++) {
                for (int i = 0; i <= j; i++) {
                    double absa = cabs(ap[packed_index++]);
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
                for (int i = j; i < nn; i++) {
                    double absa = cabs(ap[packed_index++]);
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
