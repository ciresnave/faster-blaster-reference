#include <stdlib.h>
#include <math.h>
#include <fbr_export.h>
#include "../../../include/complex_math_builtins.h"

/**
 * CGERQF - Compute RQ factorization (complex single precision)
 *
 * Computes an RQ decomposition of an m-by-n complex matrix A:
 *   A = R * Q
 * where Q is an n-by-n unitary matrix and R is m-by-n upper trapezoidal.
 * Uses sequential Householder reflectors applied from the right.
 */
FBR_EXPORT int cgerqf_ref(int m, int n, float _Complex *a, int lda, float _Complex *tau) {
    if (m < 0 || n < 0 || lda < (m > 1 ? m : 1)) return 1;
    if (m == 0 || n == 0) return 0;

    int k = (m < n) ? m : n;
    float _Complex *work = (float _Complex *)malloc(m * sizeof(float _Complex));
    if (!work) return -1;

    for (int i = k - 1; i >= 0; i--) {
        int row = m - k + i;      /* current row (0-indexed) */
        int col_end = n - k + i;  /* last column of reflector segment */

        /* Compute squared norm of a[row, 0..col_end] */
        float norm_sq = 0.0f;
        for (int j = 0; j <= col_end; j++) {
            float re = crealf(a[row + (long)j * lda]);
            float im = cimagf(a[row + (long)j * lda]);
            norm_sq += re*re + im*im;
        }
        float norm = sqrtf(norm_sq);

        if (norm == 0.0f) {
            tau[i] = 0.0f;
            continue;
        }

        float _Complex alpha = a[row + (long)col_end * lda];
        float alpha_abs = cabsf(alpha);
        /* beta = -sign(alpha/|alpha|) * norm */
        float _Complex beta = (alpha_abs > 0.0f) ? -(alpha / alpha_abs) * norm
                                                  : -(float _Complex)norm;

        tau[i] = (beta - alpha) / beta;

        /* Scale v[0..col_end-1] by 1/(alpha - beta); set v[col_end] = 1 */
        float _Complex inv = 1.0f / (alpha - beta);
        for (int j = 0; j < col_end; j++)
            a[row + (long)j * lda] *= inv;
        a[row + (long)col_end * lda] = 1.0f;

        /* Apply H = I - tau*v*v^H from right to rows 0..row:
         * A[r, j] -= tau * (sum_l A[r,l]*v[l]) * conj(v[j]) */
        for (int r = 0; r <= row; r++) {
            float _Complex dot = 0.0f;
            for (int j = 0; j <= col_end; j++)
                dot += a[r + (long)j * lda] * a[row + (long)j * lda];
            work[r] = tau[i] * dot;
        }
        for (int r = 0; r <= row; r++) {
            for (int j = 0; j <= col_end; j++)
                a[r + (long)j * lda] -= work[r] * conjf(a[row + (long)j * lda]);
        }

        /* Restore R diagonal */
        a[row + (long)col_end * lda] = beta;
    }

    free(work);
    return 0;
}

