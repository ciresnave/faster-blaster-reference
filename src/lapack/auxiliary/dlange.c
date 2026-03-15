#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <stdlib.h>

/**
 * DLANGE - Compute norm of a general matrix (double precision)
 *
 * Computes the value of the one norm, Frobenius norm, infinity norm, or
 * the largest absolute value of any matrix element of a general matrix A.
 */
double dlange_ref(char norm, int m, int n, const double *A, int lda) {
    if (m <= 0 || n <= 0) {
        return 0.0;
    }

    /* Convert to uppercase */
    if (norm >= 'a' && norm <= 'z') {
        norm = (char)(norm - 32);
    }

    if (norm == 'M') {
        /* Max norm: maximum absolute value */
        double maxval = 0.0;
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                double val = fabs(A[i + (j * lda)]);
                if (val > maxval) {
                    maxval = val;
                }
            }
        }
        return maxval;
    }
    if (norm == 'F') {
        /* Frobenius norm: sqrt(sum of squares) */
        double scale = 0.0;
        double sumsq = 0.0;
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                double val = fabs(A[i + (j * lda)]);
                if (scale < val) {
                    double temp = scale / val;
                    sumsq = 1.0 + (sumsq * temp * temp);
                    scale = val;
                } else {
                    double temp = val / scale;
                    sumsq = sumsq + (temp * temp);
                }
            }
        }
        return scale * sqrt(sumsq);
    }
    if (norm == 'O') {
        /* One norm: max column sum */
        double maxsum = 0.0;
        for (int j = 0; j < n; j++) {
            double colsum = 0.0;
            for (int i = 0; i < m; i++) {
                colsum += fabs(A[i + (j * lda)]);
            }
            if (colsum > maxsum) {
                maxsum = colsum;
            }
        }
        return maxsum;
    }
    if (norm == 'I') {
        /* Infinity norm: max row sum */
        double *rowsums = (double *)calloc((size_t)m, sizeof(double));
        if (!rowsums) {
            return -1.0;
        }

        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                rowsums[i] += fabs(A[i + (j * lda)]);
            }
        }

        double maxsum = 0.0;
        for (int i = 0; i < m; i++) {
            if (rowsums[i] > maxsum) {
                maxsum = rowsums[i];
            }
        }
        free(rowsums);
        return maxsum;
    }

    /* Invalid norm character */
    return -1.0;
}

/* Fortran-style export: dlange_(norm, m, n, A, lda, work) */
FBR_EXPORT double dlange_(const char *norm, const int *m, const int *n, const double *A, const int *lda, double *work) {
    (void)work;
    return dlange_ref(*norm, *m, *n, A, *lda);
}
