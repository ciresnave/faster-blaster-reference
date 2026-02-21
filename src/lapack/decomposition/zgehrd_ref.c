#include "../include/complex_math_builtins.h"
/* ZGEHRD_REF: Complex double precision general matrix to Hessenberg form */

int zgehrd_ref(int n, int ilo, int ihi, double _Complex *a, int lda,
               double _Complex *tau) {
    if (n <= 0 || ilo < 0 || ihi >= n || ilo > ihi) {
        return -1;
    }

    // Reduce columns from ilo to ihi-2
    for (int i = ilo; i < ihi - 1; ++i) {
        // --- Generate Householder reflection for column i ---
        long col_idx = ((long)i * (long)lda) + (long)(i + 1);
        double _Complex alpha = a[col_idx];
        double _Complex t_tau = 0.0;
        double sigma = 0.0;

        // Compute norm of a(i+2:ihi, i)
        for (int j = i + 2; j <= ihi; ++j) {
            long pos = ((long)i * (long)lda) + (long)j;
            double re = *(double *)&a[pos];
            double im = *((double *)&a[pos] + 1);
            sigma += (re * re) + (im * im);
        }
        sigma = sqrt(sigma);

        // Generate reflection
        double re_a = *(double *)&alpha;
        double im_a = *((double *)&alpha + 1);
        double mag_a = sqrt((re_a * re_a) + (im_a * im_a));

        if (sigma == 0.0 && mag_a >= 0.0) {
            t_tau = 0.0;
        } else if (sigma == 0.0 && mag_a < 0.0) {
            t_tau = -2.0;
            alpha = -alpha;
        } else {
            double beta = (mag_a >= 0.0) ? -sigma : sigma;
            t_tau = (beta - mag_a) / beta;
            alpha = beta;
        }

        tau[i] = t_tau;

        // Store reflection vector, implicit leading 1 at a(i+1, i)
        if (i + 2 <= ihi) {
            for (int j = i + 2; j <= ihi; ++j) {
                long pos = ((long)i * (long)lda) + (long)j;
                a[pos] = a[pos] / (a[col_idx] - alpha + 1.0e-10);
            }
        }
        a[col_idx] = alpha;

        // --- Apply reflection to right: A := A * (I - tau * v * v^H) ---
        if (*(double *)&t_tau != 0.0) {
            // For columns i+1 to n-1
            for (int j = i + 1; j < n; ++j) {
                double _Complex sum = 0.0;
                for (int k = i + 1; k <= ihi; ++k) {
                    long v_idx = ((long)i * (long)lda) + (long)k;
                    long a_idx = ((long)j * (long)lda) + (long)k;
                    double _Complex v_val = (k == i + 1) ? 1.0 : a[v_idx];
                    double v_re = *(double *)&v_val;
                    double v_im = *((double *)&v_val + 1);
                    double a_re = *(double *)&a[a_idx];
                    double a_im = *((double *)&a[a_idx] + 1);
                    double prod_re = (v_re * a_re) + (v_im * a_im);
                    double prod_im = (v_re * a_im) - (v_im * a_re);
                    *(double *)&sum = prod_re + *(double *)&sum;
                    *((double *)&sum + 1) = prod_im + *((double *)&sum + 1);
                }
                sum *= t_tau;
                for (int k = i + 1; k <= ihi; ++k) {
                    long v_idx = ((long)i * (long)lda) + (long)k;
                    long a_idx = ((long)j * (long)lda) + (long)k;
                    double _Complex v_val = (k == i + 1) ? 1.0 : a[v_idx];
                    a[a_idx] -= sum * v_val;
                }
            }

            // Apply to left: A := (I - tau * v * v^H) * A
            // For rows ilo to ihi
            for (int j = ilo; j <= ihi; ++j) {
                double _Complex sum = 0.0;
                for (int k = i + 1; k <= ihi; ++k) {
                    long v_idx = ((long)i * (long)lda) + (long)k;
                    long a_idx = ((long)k * (long)lda) + (long)j;
                    double _Complex v_val = (k == i + 1) ? 1.0 : a[v_idx];
                    double v_re = *(double *)&v_val;
                    double v_im = *((double *)&v_val + 1);
                    double a_re = *(double *)&a[a_idx];
                    double a_im = *((double *)&a[a_idx] + 1);
                    double prod_re = (v_re * a_re) + (v_im * a_im);
                    double prod_im = (v_re * a_im) - (v_im * a_re);
                    *(double *)&sum = prod_re + *(double *)&sum;
                    *((double *)&sum + 1) = prod_im + *((double *)&sum + 1);
                }
                sum *= t_tau;
                for (int k = i + 1; k <= ihi; ++k) {
                    long v_idx = ((long)i * (long)lda) + (long)k;
                    long a_idx = ((long)k * (long)lda) + (long)j;
                    double _Complex v_val = (k == i + 1) ? 1.0 : a[v_idx];
                    a[a_idx] -= sum * v_val;
                }
            }
        }
    }

    return 0;
}


