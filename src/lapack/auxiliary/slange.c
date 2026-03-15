#include "../../../include/blas_reference.h"
#include <stdlib.h>


/**
 * SLANGE - Compute norm of a general matrix (single precision)
 *
 * Computes the value of the one norm, Frobenius norm, infinity norm, or
 * the largest absolute value of any matrix element of a general matrix A.
 *
 * Parameters:
 *   norm: 'M'/'m' - max norm (largest absolute value)
 *         'F'/'f' - Frobenius norm
 *         'I'/'i' - infinity norm (max row sum)
 *         'O'/'o' - one norm (max column sum)
 *   m:    number of rows
 *   n:    number of columns
 *   A:    m-by-n matrix
 *   lda:  leading dimension of A
 *
 * Returns: computed norm value
 */
float slange_ref(char norm, int m, int n, const float *A, int lda) {
    if (m <= 0 || n <= 0) {
        return 0.0F;
    }

    /* Convert to uppercase */
    if (norm >= 'a' && norm <= 'z') {
        norm = (char)(norm - 32);
    }

    if (norm == 'M') {
        /* Max norm: maximum absolute value */
        float maxval = 0.0F;
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                float val = fabsf(A[i + (j * lda)]);
                if (val > maxval) {
                    maxval = val;
                }
            }
        }
        return maxval;
    }
    if (norm == 'F') {
        /* Frobenius norm: sqrt(sum of squares) */
        float scale = 0.0F;
        float sumsq = 0.0F;
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                float val = fabsf(A[i + (j * lda)]);
                if (scale < val) {
                    float temp = scale / val;
                    sumsq = 1.0F + (sumsq * temp * temp);
                    scale = val;
                } else {
                    float temp = val / scale;
                    sumsq = sumsq + (temp * temp);
                }
            }
        }
        return scale * sqrtf(sumsq);
    }
    if (norm == 'O') {
        /* One norm: max column sum */
        float maxsum = 0.0F;
        for (int j = 0; j < n; j++) {
            float colsum = 0.0F;
            for (int i = 0; i < m; i++) {
                colsum += fabsf(A[i + (j * lda)]);
            }
            if (colsum > maxsum) {
                maxsum = colsum;
            }
        }
        return maxsum;
    }
    if (norm == 'I') {
        /* Infinity norm: max row sum */
        float *rowsums = (float *)calloc((size_t)m, sizeof(float));
        if (!rowsums) {
            return -1.0F;
        }

        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                rowsums[i] += fabsf(A[i + (j * lda)]);
            }
        }

        float maxsum = 0.0F;
        for (int i = 0; i < m; i++) {
            if (rowsums[i] > maxsum) {
                maxsum = rowsums[i];
            }
        }
        free(rowsums);
        return maxsum;
    }

    /* Invalid norm character */
    return -1.0F;
}

/* Fortran-style export: slange_(norm, m, n, A, lda, work) */
LAPACK_AUX FBR_EXPORT float slange_(const char *norm, const int *m, const int *n, const float *A, const int *lda,
                                    float *work) {
    (void)work; /* work array not needed by this implementation */
    return slange_ref(*norm, *m, *n, A, *lda);
}
