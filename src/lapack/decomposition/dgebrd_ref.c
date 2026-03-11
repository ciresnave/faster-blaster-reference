#include "../include/complex_math_builtins.h"
#include <string.h>

/* DGEBRD_REF: Double precision bidiagonal reduction */

int dgebrd_ref(int m, int n, double *a, int lda, double *d, double *e,
               double *tauq, double *taup) {
    if (m <= 0 || n <= 0 || lda < m) {
        return -1;
    }

    int minmn = (m < n) ? m : n;

    for (int i = 0; i < minmn; ++i) {
        // --- Left Householder (column reduction i)
        if (i < m) {
            long idx = ((long)i * (long)lda) + (long)i;
            double alpha = a[idx];
            double tau = 0.0;
            double sigma = 0.0;

            // Compute norm of a(i+1:m, i)
            for (int j = i + 1; j < m; ++j) {
                long pos = ((long)i * (long)lda) + (long)j;
                sigma += a[pos] * a[pos];
            }
            sigma = sqrt(sigma);

            // Generate reflection
            if (sigma == 0.0 && alpha >= 0.0) {
                tau = 0.0;
            } else if (sigma == 0.0 && alpha < 0.0) {
                tau = -2.0;
                alpha = -alpha;
            } else {
                double beta = (alpha >= 0.0) ? -sigma : sigma;
                tau = (beta - alpha) / beta;
                alpha = beta;
            }

            d[i] = alpha;
            tauq[i] = tau;

            // Store reflection vector below diagonal (only when a reflection is needed)
            if (tau != 0.0) {
                if (i < m - 1) {
                    for (int j = i + 1; j < m; ++j) {
                        long pos = ((long)i * (long)lda) + (long)j;
                        a[pos] /= (a[idx] - d[i]);
                    }
                }
                a[idx] = 1.0;
            }

            // Apply reflection to columns [i+1, n)
            if (i + 1 < n && tau != 0.0) {
                for (int jj = i + 1; jj < n; ++jj) {
                    double sum = 0.0;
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
            double alpha = a[idx];
            double tau = 0.0;
            double sigma = 0.0;

            // Compute norm of a(i, i+2:n)
            for (int j = i + 2; j < n; ++j) {
                long pos = ((long)i * (long)lda) + (long)j;
                sigma += a[pos] * a[pos];
            }
            sigma = sqrt(sigma);

            // Generate reflection
            if (sigma == 0.0 && alpha >= 0.0) {
                tau = 0.0;
            } else if (sigma == 0.0 && alpha < 0.0) {
                tau = -2.0;
                alpha = -alpha;
            } else {
                double beta = (alpha >= 0.0) ? -sigma : sigma;
                tau = (beta - alpha) / beta;
                alpha = beta;
            }

            e[i] = alpha;
            taup[i] = tau;

            // Store reflection vector right of superdiagonal (only when a reflection is needed)
            if (tau != 0.0) {
                if (i + 2 < n) {
                    for (int j = i + 2; j < n; ++j) {
                        long pos = ((long)i * (long)lda) + (long)j;
                        a[pos] /= (a[idx] - e[i]);
                    }
                }
                a[idx] = 1.0;
            }

            // Apply reflection to rows [i+1, m)
            if (i + 1 < m && tau != 0.0) {
                for (int jj = i + 1; jj < m; ++jj) {
                    double sum = 0.0;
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
        e[minmn - 1] = 0.0;
    }

    return 0;
}


