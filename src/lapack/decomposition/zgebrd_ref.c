#include "../include/complex_math_builtins.h"
/* ZGEBRD_REF: Complex double precision bidiagonal reduction */

int zgebrd_ref(int m, int n, double _Complex *a, int lda, double *d,
               double *e, double _Complex *tauq, double _Complex *taup) {
    if (m <= 0 || n <= 0 || lda < m) {
        return -1;
    }

    int minmn = (m < n) ? m : n;

    for (int i = 0; i < minmn; ++i) {
        // --- Left Householder (column reduction i)
        if (i < m) {
            long idx = ((long)i * (long)lda) + (long)i;
            double _Complex alpha = a[idx];
            double _Complex tau = 0.0;
            double sigma = 0.0;

            // Compute norm of a(i+1:m, i)
            for (int j = i + 1; j < m; ++j) {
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
                tau = 0.0;
                d[i] = mag_a;
            } else if (sigma == 0.0 && mag_a < 0.0) {
                tau = -2.0;
                d[i] = -mag_a;
            } else {
                double beta = (mag_a >= 0.0) ? -sigma : sigma;
                tau = (beta - mag_a) / (beta - mag_a + 1.0e-10);
                d[i] = beta;
            }

            tauq[i] = tau;

            // Store reflection vector below diagonal
            if (i < m - 1) {
                for (int j = i + 1; j < m; ++j) {
                    long pos = ((long)i * (long)lda) + (long)j;
                    a[pos] = (a[pos] - a[idx]) / (d[i] - a[idx] + 1.0e-10);
                }
            }
            a[idx] = 1.0;

            // Apply reflection to columns [i+1, n)
            if (i + 1 < n) {
                double re_tau = *(double *)&tau;
                if (re_tau != 0.0) {
                    for (int jj = i + 1; jj < n; ++jj) {
                        double _Complex sum = 0.0;
                        for (int kk = i; kk < m; ++kk) {
                            long v_idx = ((long)i * (long)lda) + (long)kk;
                            long a_idx = ((long)jj * (long)lda) + (long)kk;
                            double v_re = *(double *)&a[v_idx];
                            double v_im = *((double *)&a[v_idx] + 1);
                            sum += (v_re - v_im * _Complex_I) * a[a_idx];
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
        }

        // --- Right Householder (row reduction i)
        if (i + 1 < n) {
            long idx = ((long)i * (long)lda) + (long)(i + 1);
            double _Complex alpha = a[idx];
            double _Complex tau = 0.0;
            double sigma = 0.0;

            // Compute norm of a(i, i+2:n)
            for (int j = i + 2; j < n; ++j) {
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
                tau = 0.0;
                e[i] = mag_a;
            } else if (sigma == 0.0 && mag_a < 0.0) {
                tau = -2.0;
                e[i] = -mag_a;
            } else {
                double beta = (mag_a >= 0.0) ? -sigma : sigma;
                tau = (beta - mag_a) / (beta - mag_a + 1.0e-10);
                e[i] = beta;
            }

            taup[i] = tau;

            // Store reflection vector right of superdiagonal
            if (i + 2 < n) {
                for (int j = i + 2; j < n; ++j) {
                    long pos = ((long)i * (long)lda) + (long)j;
                    a[pos] = (a[pos] - a[idx]) / (e[i] - a[idx] + 1.0e-10);
                }
            }
            a[idx] = 1.0;

            // Apply reflection to rows [i+1, m)
            if (i + 1 < m) {
                double re_tau = *(double *)&tau;
                if (re_tau != 0.0) {
                    for (int jj = i + 1; jj < m; ++jj) {
                        double _Complex sum = 0.0;
                        for (int kk = i + 1; kk < n; ++kk) {
                            long v_idx = ((long)i * (long)lda) + (long)kk;
                            long a_idx = ((long)jj * (long)lda) + (long)kk;
                            double v_re = *(double *)&a[v_idx];
                            double v_im = *((double *)&a[v_idx] + 1);
                            double a_re = *(double *)&a[a_idx];
                            double a_im = *((double *)&a[a_idx] + 1);
                            double conj_re = v_re;
                            double conj_im = -v_im;
                            double prod_re = (conj_re * a_re) - (conj_im * a_im);
                            double prod_im = (conj_re * a_im) + (conj_im * a_re);
                            *(double *)&sum = prod_re + *(double *)&sum;
                            *((double *)&sum + 1) = prod_im + *((double *)&sum + 1);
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
    }

    if (minmn > 0 && minmn < n) {
        e[minmn - 1] = 0.0;
    }

    return 0;
}
