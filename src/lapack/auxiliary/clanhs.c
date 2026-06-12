/* clanhs — Compute the norm of an upper Hessenberg matrix (complex single) */
#include <blas_reference.h>
#include <math.h>

/*
 * Upper Hessenberg structure: H(i,j) = 0 for i > j+1
 * Valid elements per column j: rows 0..min(j+1, n-1)
 *
 * norm: 'M' or 'm' — max absolute element
 *       '1' or 'O' — 1-norm (max column sum)
 *       'I' or 'i' — infinity norm (max row sum)
 *       'F', 'E'   — Frobenius norm (sqrt of sum of squares)
 */
LAPACK_AUX FBR_EXPORT float clanhs_(const char *norm, const int *n, const float _Complex *a, const int *lda,
                                    float *work) {
    int nn = *n;
    int ldav = *lda;
    float value = 0.0f;

    if (nn == 0)
        return 0.0f;

    char c = (*norm == 'M' || *norm == 'm')                   ? 'M'
             : (*norm == '1' || *norm == 'O' || *norm == 'o') ? '1'
             : (*norm == 'I' || *norm == 'i')                 ? 'I'
                                                              : 'F';

    if (c == 'M') {
        /* Max absolute element over all Hessenberg positions */
        for (int j = 0; j < nn; j++) {
            int imax = (j + 1 < nn) ? j + 1 : nn - 1;
            for (int i = 0; i <= imax; i++) {
                float tmp = cabsf(a[i + j * ldav]);
                if (tmp > value)
                    value = tmp;
            }
        }
    } else if (c == '1') {
        /* 1-norm: max column sum */
        for (int j = 0; j < nn; j++) {
            int imax = (j + 1 < nn) ? j + 1 : nn - 1;
            float colsum = 0.0f;
            for (int i = 0; i <= imax; i++)
                colsum += cabsf(a[i + j * ldav]);
            if (colsum > value)
                value = colsum;
        }
    } else if (c == 'I') {
        /* Infinity norm: max row sum — accumulate into work[] then take max */
        for (int i = 0; i < nn; i++)
            work[i] = 0.0f;
        for (int j = 0; j < nn; j++) {
            int imax = (j + 1 < nn) ? j + 1 : nn - 1;
            for (int i = 0; i <= imax; i++)
                work[i] += cabsf(a[i + j * ldav]);
        }
        for (int i = 0; i < nn; i++)
            if (work[i] > value)
                value = work[i];
    } else {
        /* Frobenius norm with scaled accumulation to avoid overflow */
        float scale = 0.0f, sumsq = 1.0f;
        for (int j = 0; j < nn; j++) {
            int imax = (j + 1 < nn) ? j + 1 : nn - 1;
            for (int i = 0; i <= imax; i++) {
                float re = crealf(a[i + j * ldav]);
                float im = cimagf(a[i + j * ldav]);
                if (re != 0.0f) {
                    float absr = fabsf(re);
                    if (scale < absr) {
                        sumsq = 1.0f + sumsq * (scale / absr) * (scale / absr);
                        scale = absr;
                    } else
                        sumsq += (absr / scale) * (absr / scale);
                }
                if (im != 0.0f) {
                    float absi = fabsf(im);
                    if (scale < absi) {
                        sumsq = 1.0f + sumsq * (scale / absi) * (scale / absi);
                        scale = absi;
                    } else
                        sumsq += (absi / scale) * (absi / scale);
                }
            }
        }
        value = scale * sqrtf(sumsq);
    }
    return value;
}
