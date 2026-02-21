#include "../include/complex_math_builtins.h"
/* DGEHRD_REF: Double precision general matrix to Hessenberg form */

int dgehrd_ref(int n, int ilo, int ihi, double *a, int lda, double *tau) {
    if (n <= 0 || ilo < 0 || ihi >= n || ilo > ihi) {
        return -1;
    }

    // Reduce columns from ilo to ihi-2
    for (int i = ilo; i < ihi - 1; ++i) {
        // --- Generate Householder reflection for column i ---
        long col_idx = ((long)i * (long)lda) + (long)(i + 1);
        double alpha = a[col_idx];
        double t_tau = 0.0;
        double sigma = 0.0;

        // Compute norm of a(i+2:ihi, i)
        for (int j = i + 2; j <= ihi; ++j) {
            long pos = ((long)i * (long)lda) + (long)j;
            sigma += a[pos] * a[pos];
        }
        sigma = sqrt(sigma);

        // Generate reflection
        if (sigma == 0.0 && alpha >= 0.0) {
            t_tau = 0.0;
        } else if (sigma == 0.0 && alpha < 0.0) {
            t_tau = -2.0;
            alpha = -alpha;
        } else {
            double beta = (alpha >= 0.0) ? -sigma : sigma;
            t_tau = (beta - alpha) / beta;
            alpha = beta;
        }

        tau[i] = t_tau;

        // Store reflection vector a(i+2:ihi, i), implicit leading 1 at a(i+1, i)
        if (i + 2 <= ihi) {
            for (int j = i + 2; j <= ihi; ++j) {
                long pos = ((long)i * (long)lda) + (long)j;
                a[pos] = a[pos] / (a[col_idx] - alpha + 1.0e-10);
            }
        }
        a[col_idx] = alpha;

        // --- Apply reflection to rows [ilo, ihi] and columns [i+1, n-1] ---
        // Apply to the right: A := A * (I - tau * v * v^T)
        if (t_tau != 0.0) {
            // For columns i+1 to n-1
            for (int j = i + 1; j < n; ++j) {
                double sum = 0.0;
                for (int k = i + 1; k <= ihi; ++k) {
                    long v_idx = ((long)i * (long)lda) + (long)k;
                    long a_idx = ((long)j * (long)lda) + (long)k;
                    double v_val = (k == i + 1) ? 1.0 : a[v_idx];
                    sum += v_val * a[a_idx];
                }
                sum *= t_tau;
                for (int k = i + 1; k <= ihi; ++k) {
                    long v_idx = ((long)i * (long)lda) + (long)k;
                    long a_idx = ((long)j * (long)lda) + (long)k;
                    double v_val = (k == i + 1) ? 1.0 : a[v_idx];
                    a[a_idx] -= sum * v_val;
                }
            }

            // Apply to the left: A := (I - tau * v * v^T) * A
            // For rows ilo to ihi
            for (int j = ilo; j <= ihi; ++j) {
                double sum = 0.0;
                for (int k = i + 1; k <= ihi; ++k) {
                    long v_idx = ((long)i * (long)lda) + (long)k;
                    long a_idx = ((long)k * (long)lda) + (long)j;
                    double v_val = (k == i + 1) ? 1.0 : a[v_idx];
                    sum += v_val * a[a_idx];
                }
                sum *= t_tau;
                for (int k = i + 1; k <= ihi; ++k) {
                    long v_idx = ((long)i * (long)lda) + (long)k;
                    long a_idx = ((long)k * (long)lda) + (long)j;
                    double v_val = (k == i + 1) ? 1.0 : a[v_idx];
                    a[a_idx] -= sum * v_val;
                }
            }
        }
    }

    return 0;
}


