#include <stdlib.h>
#include <math.h>
#include <fbr_export.h>

/**
 * DGERQF - Compute RQ factorization (double precision)
 *
 * Computes an RQ decomposition of an m-by-n matrix A:
 *   A = R * Q
 * where Q is an n-by-n orthogonal matrix and R is m-by-n upper trapezoidal.
 * Uses sequential Householder reflectors applied from the right.
 */
FBR_EXPORT int dgerqf_ref(int m, int n, double *a, int lda, double *tau) {
    if (m < 0 || n < 0 || lda < (m > 1 ? m : 1)) return 1;
    if (m == 0 || n == 0) return 0;

    int k = (m < n) ? m : n;
    double *work = (double *)malloc(m * sizeof(double));
    if (!work) return -1;

    for (int i = k - 1; i >= 0; i--) {
        int row = m - k + i;      /* current row (0-indexed) */
        int col_end = n - k + i;  /* last column of reflector segment */

        /* Compute squared norm of a[row, 0..col_end] */
        double norm_sq = 0.0;
        for (int j = 0; j <= col_end; j++) {
            double v = a[row + (long)j * lda];
            norm_sq += v * v;
        }
        double norm = sqrt(norm_sq);

        if (norm == 0.0) {
            tau[i] = 0.0;
            continue;
        }

        double alpha = a[row + (long)col_end * lda];
        /* beta = -sign(alpha) * norm */
        double beta = (alpha >= 0.0) ? -norm : norm;

        tau[i] = (beta - alpha) / beta;

        /* Scale v[0..col_end-1] by 1/(alpha - beta); set v[col_end] = 1 */
        double inv = 1.0 / (alpha - beta);
        for (int j = 0; j < col_end; j++)
            a[row + (long)j * lda] *= inv;
        a[row + (long)col_end * lda] = 1.0;

        /* Apply H = I - tau*v*v^T from right to rows 0..row:
         * A[r, j] -= tau * (sum_l A[r,l]*v[l]) * v[j] */
        for (int r = 0; r <= row; r++) {
            double dot = 0.0;
            for (int j = 0; j <= col_end; j++)
                dot += a[r + (long)j * lda] * a[row + (long)j * lda];
            work[r] = tau[i] * dot;
        }
        for (int r = 0; r <= row; r++) {
            for (int j = 0; j <= col_end; j++)
                a[r + (long)j * lda] -= work[r] * a[row + (long)j * lda];
        }

        /* Restore R diagonal */
        a[row + (long)col_end * lda] = beta;
    }

    free(work);
    return 0;
}


