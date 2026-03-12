/* slanhs — Compute the norm of an upper Hessenberg matrix (single precision) */
#include <blas_reference.h>
#include <math.h>

/*
 * Upper Hessenberg: H(i,j) = 0 for i > j+1
 * Valid elements per column j: rows 0..min(j+1, n-1)
 *
 * Uses result output param (matches calling convention in wrappers)
 */
FBR_EXPORT void slanhs_(const char *norm, int *n, float *a, int *lda, float *work, float *result) {
    int nn = *n;
    int ldav = *lda;
    float value = 0.0F;

    if (nn == 0) {
        *result = 0.0F;
        return;
    }

    char c = (*norm == 'M' || *norm == 'm')                   ? 'M'
             : (*norm == '1' || *norm == 'O' || *norm == 'o') ? '1'
             : (*norm == 'I' || *norm == 'i')                 ? 'I'
                                                              : 'F';

    if (c == 'M') {
        for (int j = 0; j < nn; j++) {
            int imax = (j + 1 < nn) ? j + 1 : nn - 1;
            for (int i = 0; i <= imax; i++) {
                float tmp = fabsf(a[i + j * ldav]);
                if (tmp > value) {
                    value = tmp;
                }
            }
        }
    } else if (c == '1') {
        for (int j = 0; j < nn; j++) {
            int imax = (j + 1 < nn) ? j + 1 : nn - 1;
            float colsum = 0.0F;
            for (int i = 0; i <= imax; i++) {
                colsum += fabsf(a[i + j * ldav]);
            }
            if (colsum > value) {
                value = colsum;
            }
        }
    } else if (c == 'I') {
        for (int i = 0; i < nn; i++) {
            work[i] = 0.0F;
        }
        for (int j = 0; j < nn; j++) {
            int imax = (j + 1 < nn) ? j + 1 : nn - 1;
            for (int i = 0; i <= imax; i++) {
                work[i] += fabsf(a[i + j * ldav]);
            }
        }
        for (int i = 0; i < nn; i++) {
            if (work[i] > value) {
                value = work[i];
            }
        }
    } else {
        /* Frobenius norm with scaled accumulation */
        float scale = 0.0F;
        float sumsq = 1.0F;
        for (int j = 0; j < nn; j++) {
            int imax = (j + 1 < nn) ? j + 1 : nn - 1;
            for (int i = 0; i <= imax; i++) {
                float absa = fabsf(a[i + j * ldav]);
                if (absa > 0.0F) {
                    if (scale < absa) {
                        sumsq = 1.0F + sumsq * ((scale / absa) * (scale / absa));
                        scale = absa;
                    } else {
                        sumsq += (absa / scale) * (absa / scale);
                    }
                }
            }
        }
        value = scale * sqrtf(sumsq);
    }
    *result = value;
}

/* slanhs: no-underscore C alias */
FBR_EXPORT void slanhs(const char *norm, int *n, float *a, int *lda, float *work, float *result) {
    slanhs_(norm, n, a, lda, work, result);
}
