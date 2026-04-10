/* slansb — Compute the norm of a symmetric banded matrix (single precision) */
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX FBR_EXPORT float slansb_(char *norm, char *uplo, int *n, int *k, float *ab, int *ldab, float *work) {
    int nn = *n;
    int kk = *k;
    int ldabv = *ldab;
    float value = 0.0F;

    if (nn == 0) {
        return 0.0F;
    }

    if (*norm == 'M' || *norm == 'm') {
        if (*uplo == 'U' || *uplo == 'u') {
            for (int j = 0; j < nn; j++) {
                int i0 = (j - kk > 0) ? j - kk : 0;
                for (int i = i0; i <= j; i++) {
                    float temp = fabsf(ab[(kk + i - j) + j * ldabv]);
                    if (temp > value) {
                        value = temp;
                    }
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                int i1 = (j + kk < nn - 1) ? j + kk : nn - 1;
                for (int i = j; i <= i1; i++) {
                    float temp = fabsf(ab[(i - j) + j * ldabv]);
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

        if (*uplo == 'U' || *uplo == 'u') {
            for (int j = 0; j < nn; j++) {
                int i0 = (j - kk > 0) ? j - kk : 0;
                for (int i = i0; i <= j; i++) {
                    float temp = fabsf(ab[(kk + i - j) + j * ldabv]);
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
                    float temp = fabsf(ab[(i - j) + j * ldabv]);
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

        if (*uplo == 'U' || *uplo == 'u') {
            for (int j = 0; j < nn; j++) {
                int i0 = (j - kk > 0) ? j - kk : 0;
                for (int i = i0; i <= j; i++) {
                    float absa = fabsf(ab[(kk + i - j) + j * ldabv]);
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
                int i1 = (j + kk < nn - 1) ? j + kk : nn - 1;
                for (int i = j; i <= i1; i++) {
                    float absa = fabsf(ab[(i - j) + j * ldabv]);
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
