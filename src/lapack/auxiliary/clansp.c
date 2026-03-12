/* clansp — Compute the norm of a symmetric (complex single) packed matrix */
#include <blas_reference.h>
#include <math.h>

/*
 * Upper packed: element (i,j) with i<=j is at ap[i + j*(j+1)/2]
 * Lower packed: element (i,j) with i>=j is at ap[i-j + j*(2n-j-1)/2]
 *
 * norm: 'M' max-abs, '1'/'O' 1-norm, 'I' inf-norm, 'F'/'E' Frobenius
 * Since A is symmetric, 1-norm == inf-norm.
 */
LAPACK_AUX FBR_EXPORT float clansp_(char *norm, char *uplo, int *n, float _Complex *ap, float *work) {
    int nn = *n;
    float value = 0.0F;

    if (nn == 0)
        return 0.0F;

    if (*norm == 'M' || *norm == 'm') {
        int k = 0;
        for (int j = 0; j < nn; j++) {
            int i0 = (*uplo == 'U' || *uplo == 'u') ? 0 : j;
            int i1 = (*uplo == 'U' || *uplo == 'u') ? j : nn - 1;
            for (int i = i0; i <= i1; i++) {
                float tmp = cabsf(ap[k++]);
                if (tmp > value) {
                    value = tmp;
                }
            }
        }
    } else if (*norm == '1' || *norm == 'O' || *norm == 'o' || *norm == 'I' || *norm == 'i') {
        /* 1-norm = inf-norm for symmetric matrix */
        for (int i = 0; i < nn; i++) {
            work[i] = 0.0F;
        }
        if (*uplo == 'U' || *uplo == 'u') {
            int k = 0;
            for (int j = 0; j < nn; j++) {
                for (int i = 0; i <= j; i++) {
                    float val = cabsf(ap[k++]);
                    work[j] += val;
                    if (i != j) {
                        work[i] += val;
                    }
                }
            }
        } else {
            int k = 0;
            for (int j = 0; j < nn; j++) {
                for (int i = j; i < nn; i++) {
                    float val = cabsf(ap[k++]);
                    work[j] += val;
                    if (i != j) {
                        work[i] += val;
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
        /* Frobenius norm: off-diagonal elements counted twice */
        float scale = 0.0F;
        float sumsq = 1.0F;
        if (*uplo == 'U' || *uplo == 'u') {
            int k = 0;
            for (int j = 0; j < nn; j++) {
                for (int i = 0; i <= j; i++) {
                    float re = crealf(ap[k]);
                    float im = cimagf(ap[k]);
                    k++;
                    float absa = cabsf(ap[k - 1]);
                    (void)re;
                    (void)im;
                    if (absa > 0.0F) {
                        float wt = (i == j) ? 1.0F : 2.0F;
                        if (scale < absa) {
                            sumsq = wt + sumsq * (scale / absa) * (scale / absa);
                            scale = absa;
                        } else {
                            sumsq += wt * (absa / scale) * (absa / scale);
                        }
                    }
                }
            }
        } else {
            int k = 0;
            for (int j = 0; j < nn; j++) {
                for (int i = j; i < nn; i++) {
                    float absa = cabsf(ap[k++]);
                    if (absa > 0.0F) {
                        float wt = (i == j) ? 1.0F : 2.0F;
                        if (scale < absa) {
                            sumsq = wt + sumsq * (scale / absa) * (scale / absa);
                            scale = absa;
                        } else {
                            sumsq += wt * (absa / scale) * (absa / scale);
                        }
                    }
                }
            }
        }
        value = scale * sqrtf(sumsq);
    }
    return value;
}

