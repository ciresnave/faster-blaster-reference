#include "../include/complex_math_builtins.h"
/* CGEHRD_REF: Complex single precision general matrix to Hessenberg form */

int cgehrd_ref(int n, int ilo, int ihi, float _Complex *a, int lda,
               float _Complex *tau) {
    if (n <= 0 || ilo < 0 || ihi >= n || ilo > ihi) {
        return -1;
    }

    // Reduce columns from ilo to ihi-2
    for (int i = ilo; i < ihi - 1; ++i) {
        // --- Generate Householder reflection for column i ---
        long col_idx = ((long)i * (long)lda) + (long)(i + 1);
        float _Complex alpha = a[col_idx];
        float _Complex t_tau = 0.0F;
        float sigma = 0.0F;

        // Compute norm of a(i+2:ihi, i)
        for (int j = i + 2; j <= ihi; ++j) {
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
            t_tau = 0.0F;
        } else if (sigma == 0.0F && mag_a < 0.0F) {
            t_tau = -2.0F;
            alpha = -alpha;
        } else {
            float beta = (mag_a >= 0.0F) ? -sigma : sigma;
            t_tau = (beta - mag_a) / beta;
            alpha = beta;
        }

        tau[i] = t_tau;

        // Store reflection vector, implicit leading 1 at a(i+1, i)
        if (i + 2 <= ihi) {
            for (int j = i + 2; j <= ihi; ++j) {
                long pos = ((long)i * (long)lda) + (long)j;
                a[pos] = a[pos] / (a[col_idx] - alpha + 1.0e-10F);
            }
        }
        a[col_idx] = alpha;

        // --- Apply reflection to right: A := A * (I - tau * v * v^H) ---
        if (*(float *)&t_tau != 0.0F) {
            // For columns i+1 to n-1
            for (int j = i + 1; j < n; ++j) {
                float _Complex sum = 0.0F;
                for (int k = i + 1; k <= ihi; ++k) {
                    long v_idx = ((long)i * (long)lda) + (long)k;
                    long a_idx = ((long)j * (long)lda) + (long)k;
                    float _Complex v_val = (k == i + 1) ? 1.0F : a[v_idx];
                    float v_re = *(float *)&v_val;
                    float v_im = *((float *)&v_val + 1);
                    float a_re = *(float *)&a[a_idx];
                    float a_im = *((float *)&a[a_idx] + 1);
                    float prod_re = (v_re * a_re) + (v_im * a_im);
                    float prod_im = (v_re * a_im) - (v_im * a_re);
                    *(float *)&sum = prod_re + *(float *)&sum;
                    *((float *)&sum + 1) = prod_im + *((float *)&sum + 1);
                }
                sum *= t_tau;
                for (int k = i + 1; k <= ihi; ++k) {
                    long v_idx = ((long)i * (long)lda) + (long)k;
                    long a_idx = ((long)j * (long)lda) + (long)k;
                    float _Complex v_val = (k == i + 1) ? 1.0F : a[v_idx];
                    a[a_idx] -= sum * v_val;
                }
            }

            // Apply to left: A := (I - tau * v * v^H) * A
            // For rows ilo to ihi
            for (int j = ilo; j <= ihi; ++j) {
                float _Complex sum = 0.0F;
                for (int k = i + 1; k <= ihi; ++k) {
                    long v_idx = ((long)i * (long)lda) + (long)k;
                    long a_idx = ((long)k * (long)lda) + (long)j;
                    float _Complex v_val = (k == i + 1) ? 1.0F : a[v_idx];
                    float v_re = *(float *)&v_val;
                    float v_im = *((float *)&v_val + 1);
                    float a_re = *(float *)&a[a_idx];
                    float a_im = *((float *)&a[a_idx] + 1);
                    float prod_re = (v_re * a_re) + (v_im * a_im);
                    float prod_im = (v_re * a_im) - (v_im * a_re);
                    *(float *)&sum = prod_re + *(float *)&sum;
                    *((float *)&sum + 1) = prod_im + *((float *)&sum + 1);
                }
                sum *= t_tau;
                for (int k = i + 1; k <= ihi; ++k) {
                    long v_idx = ((long)i * (long)lda) + (long)k;
                    long a_idx = ((long)k * (long)lda) + (long)j;
                    float _Complex v_val = (k == i + 1) ? 1.0F : a[v_idx];
                    a[a_idx] -= sum * v_val;
                }
            }
        }
    }

    return 0;
}


