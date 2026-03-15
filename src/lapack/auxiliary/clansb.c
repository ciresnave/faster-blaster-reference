/* clansb — Compute the norm of a symmetric banded matrix (complex single) */
#include <blas_reference.h>
#include <math.h>

/*
 * A is an n-by-n symmetric band matrix with k super-diagonals.
 * Storage in band format: AB(k+1+i-j, j) = A(i,j) for max(0,j-k)<=i<=j (upper)
 * Or AB(1+i-j, j) = A(i,j) for j<=i<=min(n-1, j+k) (lower)
 * ldab = leading dimension of AB.
 */
LAPACK_AUX FBR_EXPORT float clansb_(char *norm, char *uplo, int *n, int *k, float _Complex *ab, int *ldab, float *work) {
    int nn = *n;
    int kk = *k;
    int ldabv = *ldab;
    float value = 0.0F;

    if (nn == 0)
        return 0.0F;

    if (*norm == 'M' || *norm == 'm') {
        if (*uplo == 'U' || *uplo == 'u') {
            for (int j = 0; j < nn; j++) {
                int i0 = (j - kk > 0) ? j - kk : 0;
                for (int i = i0; i <= j; i++) {
                    float tmp = cabsf(ab[(kk + i - j) + j * ldabv]);
                    if (tmp > value) {
                        value = tmp;
                    }
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                int i1 = (j + kk < nn - 1) ? j + kk : nn - 1;
                for (int i = j; i <= i1; i++) {
                    float tmp = cabsf(ab[(i - j) + j * ldabv]);
                    if (tmp > value) {
                        value = tmp;
                    }
                }
            }
        }
    } else if (*norm == '1' || *norm == 'O' || *norm == 'o' || *norm == 'I' || *norm == 'i') {
        /* 1-norm = inf-norm for symmetric matrix */
        for (int i = 0; i < nn; i++) {
            work[i] = 0.0F;
        }
        if (*uplo == 'U' || *uplo == 'u') {
            for (int j = 0; j < nn; j++) {
                int i0 = (j - kk > 0) ? j - kk : 0;
                for (int i = i0; i <= j; i++) {
                    float val = cabsf(ab[(kk + i - j) + j * ldabv]);
                    work[j] += val;
                    if (i != j) {
                        work[i] += val;
                    }
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                int i1 = (j + kk < nn - 1) ? j + kk : nn - 1;
                for (int i = j; i <= i1; i++) {
                    float val = cabsf(ab[(i - j) + j * ldabv]);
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
        /* Frobenius: off-diagonal counted twice */
        float scale = 0.0F;
        float sumsq = 1.0F;
        if (*uplo == 'U' || *uplo == 'u') {
            for (int j = 0; j < nn; j++) {
                int i0 = (j - kk > 0) ? j - kk : 0;
                for (int i = i0; i <= j; i++) {
                    float absa = cabsf(ab[(kk + i - j) + j * ldabv]);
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
            for (int j = 0; j < nn; j++) {
                int i1 = (j + kk < nn - 1) ? j + kk : nn - 1;
                for (int i = j; i <= i1; i++) {
                    float absa = cabsf(ab[(i - j) + j * ldabv]);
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
