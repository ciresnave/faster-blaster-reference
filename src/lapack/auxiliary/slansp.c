/* slansp — Compute the norm of a symmetric packed matrix (single precision) */
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX FBR_EXPORT float slansp_(char *norm, char *uplo, int *n, float *ap, float *work) {
    int nn = *n;
    float value = 0.0F;

    if (nn == 0) {
        return 0.0F;
    }

    if (*norm == 'M' || *norm == 'm') {
        int packed_index = 0;
        if (*uplo == 'U' || *uplo == 'u') {
            for (int j = 0; j < nn; j++) {
                for (int i = 0; i <= j; i++) {
                    float temp = fabsf(ap[packed_index++]);
                    if (temp > value) {
                        value = temp;
                    }
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                for (int i = j; i < nn; i++) {
                    float temp = fabsf(ap[packed_index++]);
                    if (temp > value) {
                        value = temp;
                    }
                }
            }
        }
    } else if (*norm == '1' || *norm == 'O' || *norm == 'o' || *norm == 'I' || *norm == 'i') {
        for (int i = 0; i < nn; i++) {
            work[i] = 0.0F;
        }

        int packed_index = 0;
        if (*uplo == 'U' || *uplo == 'u') {
            for (int j = 0; j < nn; j++) {
                for (int i = 0; i <= j; i++) {
                    float temp = fabsf(ap[packed_index++]);
                    work[j] += temp;
                    if (i != j) {
                        work[i] += temp;
                    }
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                for (int i = j; i < nn; i++) {
                    float temp = fabsf(ap[packed_index++]);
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
        float scale = 0.0F;
        float sumsq = 1.0F;
        int packed_index = 0;

        if (*uplo == 'U' || *uplo == 'u') {
            for (int j = 0; j < nn; j++) {
                for (int i = 0; i <= j; i++) {
                    float absa = fabsf(ap[packed_index++]);
                    if (absa > 0.0F) {
                        float weight = (i == j) ? 1.0F : 2.0F;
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
                    float absa = fabsf(ap[packed_index++]);
                    if (absa > 0.0F) {
                        float weight = (i == j) ? 1.0F : 2.0F;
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

        value = scale * sqrtf(sumsq);
    }

    return value;
}
