#include "../include/complex_math_builtins.h"
/* CGEBRD_REF: Complex single precision bidiagonal reduction */

int cgebrd_ref(int m, int n, float _Complex *a, int lda, float *d, float *e,
               float _Complex *tauq, float _Complex *taup) {
    if (m <= 0 || n <= 0 || lda < m) {
        return -1;
    }

    int minmn = (m < n) ? m : n;

    for (int i = 0; i < minmn; ++i) {
        // --- Left Householder (column reduction i)
        if (i < m) {
            long idx = ((long)i * (long)lda) + (long)i;
            float _Complex alpha = a[idx];
            float _Complex tau = 0.0F;
            float sigma = 0.0F;

            // Compute norm of a(i+1:m, i)
            for (int j = i + 1; j < m; ++j) {
                long pos = ((long)i * (long)lda) + (long)j;
                float re = *(float *)&a[pos];
                float im = *((float *)&a[pos] + 1);
                sigma += (re * re) + (im * im);
            }
            sigma = sqrtf(sigma);

            // Generate reflection
            float re_a = *(float *)&alpha;
            float im_a = *((float *)&alpha + 1);
            float mag_a = sqrtf((re_a * re_a) + (im_a * im_a));

            if (sigma == 0.0F && mag_a >= 0.0F) {
                tau = 0.0F;
                d[i] = mag_a;
            } else if (sigma == 0.0F && mag_a < 0.0F) {
                tau = -2.0F;
                d[i] = -mag_a;
            } else {
                float beta = (mag_a >= 0.0F) ? -sigma : sigma;
                tau = (beta - mag_a) / (beta - mag_a + 1.0e-10F);
                d[i] = beta;
            }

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
            if (i + 1 < n) {
                float re_tau = *(float *)&tau;
                if (re_tau != 0.0F) {
                    for (int jj = i + 1; jj < n; ++jj) {
                        float _Complex sum = 0.0F;
                        for (int kk = i; kk < m; ++kk) {
                            long v_idx = ((long)i * (long)lda) + (long)kk;
                            long a_idx = ((long)jj * (long)lda) + (long)kk;
                            float v_re = *(float *)&a[v_idx];
                            float v_im = *((float *)&a[v_idx] + 1);
                            float a_re = *(float *)&a[a_idx];
                            float a_im = *((float *)&a[a_idx] + 1);
                            float conj_re = v_re;
                            float conj_im = -v_im;
                            float prod_re = (conj_re * a_re) - (conj_im * a_im);
                            float prod_im = (conj_re * a_im) + (conj_im * a_re);
                            *(float *)&sum = prod_re + *(float *)&sum;
                            *((float *)&sum + 1) = prod_im + *((float *)&sum + 1);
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
            float _Complex alpha = a[idx];
            float _Complex tau = 0.0F;
            float sigma = 0.0F;

            // Compute norm of a(i, i+2:n)
            for (int j = i + 2; j < n; ++j) {
                long pos = ((long)i * (long)lda) + (long)j;
                float re = *(float *)&a[pos];
                float im = *((float *)&a[pos] + 1);
                sigma += (re * re) + (im * im);
            }
            sigma = sqrtf(sigma);

            // Generate reflection
            float re_a = *(float *)&alpha;
            float im_a = *((float *)&alpha + 1);
            float mag_a = sqrtf((re_a * re_a) + (im_a * im_a));

            if (sigma == 0.0F && mag_a >= 0.0F) {
                tau = 0.0F;
                e[i] = mag_a;
            } else if (sigma == 0.0F && mag_a < 0.0F) {
                tau = -2.0F;
                e[i] = -mag_a;
            } else {
                float beta = (mag_a >= 0.0F) ? -sigma : sigma;
                tau = (beta - mag_a) / (beta - mag_a + 1.0e-10F);
                e[i] = beta;
            }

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
            if (i + 1 < m) {
                float re_tau = *(float *)&tau;
                if (re_tau != 0.0F) {
                    for (int jj = i + 1; jj < m; ++jj) {
                        float _Complex sum = 0.0F;
                        for (int kk = i + 1; kk < n; ++kk) {
                            long v_idx = ((long)i * (long)lda) + (long)kk;
                            long a_idx = ((long)jj * (long)lda) + (long)kk;
                            float v_re = *(float *)&a[v_idx];
                            float v_im = *((float *)&a[v_idx] + 1);
                            float a_re = *(float *)&a[a_idx];
                            float a_im = *((float *)&a[a_idx] + 1);
                            float conj_re = v_re;
                            float conj_im = -v_im;
                            float prod_re = (conj_re * a_re) - (conj_im * a_im);
                            float prod_im = (conj_re * a_im) + (conj_im * a_re);
                            *(float *)&sum = prod_re + *(float *)&sum;
                            *((float *)&sum + 1) = prod_im + *((float *)&sum + 1);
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
        e[minmn - 1] = 0.0F;
    }

    return 0;
}


