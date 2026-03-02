/* Priority 11: Bidiagonal Reduction (GEBRD)
 *
 * Reduces general matrix to bidiagonal form A = U * B * V^T
 * Householder vectors stored in matrix and tau arrays
 */

#include <string.h>
#include <math.h>

int sgebrd_ref(int m, int n, float *a, int lda, float *d, float *e,
               float *tauq, float *taup) {
    if (m <= 0 || n <= 0 || lda < m) {
        return -1;
    }

    int minmn = (m < n) ? m : n;

    for (int i = 0; i < minmn; ++i) {
        // --- Left Householder (column reduction i)
        if (i < m) {
            long idx = ((long)i * (long)lda) + (long)i;
            float alpha = a[idx];
            float tau = 0.0F;
            float sigma = 0.0F;

            // Compute norm of a(i+1:m, i)
            for (int j = i + 1; j < m; ++j) {
                long pos = ((long)i * (long)lda) + (long)j;
                sigma += a[pos] * a[pos];
            }
            sigma = sqrtf(sigma);

            // Generate reflection
            if (sigma == 0.0F && alpha >= 0.0F) {
                tau = 0.0F;
            } else if (sigma == 0.0F && alpha < 0.0F) {
                tau = -2.0F;
                alpha = -alpha;
            } else {
                float beta = (alpha >= 0.0F) ? -sigma : sigma;
                tau = (beta - alpha) / beta;
                alpha = beta;
            }

            d[i] = alpha;
            tauq[i] = tau;

            // Store reflection vector below diagonal
            if (i < m - 1) {
                for (int j = i + 1; j < m; ++j) {
                    long pos = ((long)i * (long)lda) + (long)j;
                    a[pos] = (a[pos] - a[idx]) / (d[i] - a[idx] + 1.0e-10F);
                }
            }
            a[idx] = 1.0F;

            // Apply reflection to columns [i+1, n)
            if (i + 1 < n && tau != 0.0F) {
                for (int jj = i + 1; jj < n; ++jj) {
                    float sum = 0.0F;
                    for (int kk = i; kk < m; ++kk) {
                        long v_idx = ((long)i * (long)lda) + (long)kk;
                        long a_idx = ((long)jj * (long)lda) + (long)kk;
                        sum += a[v_idx] * a[a_idx];
                    }
                    sum *= tau;
                    for (int kk = i; kk < m; ++kk) {
                        long v_idx = ((long)i * (long)lda) + (long)kk;
                        long a_idx = ((long)jj * (long)lda) + (long)kk;
                        a[a_idx] -= sum * a[v_idx];
                    }
                }
            }
        }

        // --- Right Householder (row reduction i)
        if (i + 1 < n) {
            long idx = ((long)i * (long)lda) + (long)(i + 1);
            float alpha = a[idx];
            float tau = 0.0F;
            float sigma = 0.0F;

            // Compute norm of a(i, i+2:n)
            for (int j = i + 2; j < n; ++j) {
                long pos = ((long)i * (long)lda) + (long)j;
                sigma += a[pos] * a[pos];
            }
            sigma = sqrtf(sigma);

            // Generate reflection
            if (sigma == 0.0F && alpha >= 0.0F) {
                tau = 0.0F;
            } else if (sigma == 0.0F && alpha < 0.0F) {
                tau = -2.0F;
                alpha = -alpha;
            } else {
                float beta = (alpha >= 0.0F) ? -sigma : sigma;
                tau = (beta - alpha) / beta;
                alpha = beta;
            }

            e[i] = alpha;
            taup[i] = tau;

            // Store reflection vector right of superdiagonal
            if (i + 2 < n) {
                for (int j = i + 2; j < n; ++j) {
                    long pos = ((long)i * (long)lda) + (long)j;
                    a[pos] = (a[pos] - a[idx]) / (e[i] - a[idx] + 1.0e-10F);
                }
            }
            a[idx] = 1.0F;

            // Apply reflection to rows [i+1, m)
            if (i + 1 < m && tau != 0.0F) {
                for (int jj = i + 1; jj < m; ++jj) {
                    float sum = 0.0F;
                    for (int kk = i + 1; kk < n; ++kk) {
                        long v_idx = ((long)i * (long)lda) + (long)kk;
                        long a_idx = ((long)jj * (long)lda) + (long)kk;
                        sum += a[v_idx] * a[a_idx];
                    }
                    sum *= tau;
                    for (int kk = i + 1; kk < n; ++kk) {
                        long v_idx = ((long)i * (long)lda) + (long)kk;
                        long a_idx = ((long)jj * (long)lda) + (long)kk;
                        a[a_idx] -= sum * a[v_idx];
                    }
                }
            }
        }
    }

    if (minmn > 0 && minmn < n) {
        e[minmn - 1] = 0.0F;
    }

    return 0;
}

