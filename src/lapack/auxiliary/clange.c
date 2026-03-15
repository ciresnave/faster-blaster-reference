#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <stdlib.h>


/**
 * CLANGE - Compute norm of a general complex matrix (single precision)
 *
 * Computes the value of the one norm, Frobenius norm, infinity norm, or
 * the largest absolute value of any matrix element of a general complex matrix A.
 */
float clange_ref(char norm, int m, int n, const float _Complex *A, int lda) {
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
                float _Complex z = A[i + (j * lda)];
                /* Extract real and imaginary parts using pointer cast */
                const float *components = (const float *)(void *)&z;
                float re = components[0];
                float im = components[1];
                float val = sqrtf(re * re + im * im);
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
                float _Complex z = A[i + (j * lda)];
                const float *components = (const float *)(void *)&z;
                float re = components[0];
                float im = components[1];
                float val = sqrtf(re * re + im * im);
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
                float _Complex z = A[i + (j * lda)];
                const float *components = (const float *)(void *)&z;
                float re = components[0];
                float im = components[1];
                colsum += sqrtf(re * re + im * im);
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
                float _Complex z = A[i + (j * lda)];
                const float *components = (const float *)(void *)&z;
                float re = components[0];
                float im = components[1];
                rowsums[i] += sqrtf(re * re + im * im);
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

/* Fortran-style export: clange_(norm, m, n, A, lda, work) */
LAPACK_AUX FBR_EXPORT float clange_(const char *norm, const int *m, const int *n, const float _Complex *A,
                                    const int *lda, float *work) {
    (void)work;
    return clange_ref(*norm, *m, *n, A, *lda);
}
