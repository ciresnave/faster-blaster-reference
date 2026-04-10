/**
 * @file slasv2.c
 * @brief SLASV2 - Compute SVD of 2x2 upper triangular matrix (single)
 *
 * Computes the singular value decomposition of a 2-by-2 upper triangular matrix:
 *   [  f   g  ]
 *   [  0   h  ]
 *
 * On output, ssmin <= ssmax are the singular values, and:
 *   [ cs  -sn ] [  f  g  ] [ csr  snr ] = [ ssmax     0   ]
 *   [ sn   cs ] [  0  h  ] [-snr  csr ]   [     0  ssmin  ]
 *
 * Parameters:
 *   f (in): (1,1) element
 *   g (in): (1,2) element
 *   h (in): (2,2) element
 *   ssmin (out): smaller singular value
 *   ssmax (out): larger singular value
 *   snr (out): right rotation sine
 *   csr (out): right rotation cosine
 *   sn (out): left rotation sine
 *   cs (out): left rotation cosine
 */
#include <blas_reference.h>
#include <math.h>

extern float slamch_(const char *cmach);

static float fb_signf(float magnitude, float sign_source) {
    return (sign_source < 0.0F) ? -fabsf(magnitude) : fabsf(magnitude);
}

LAPACK_AUX FBR_EXPORT void slasv2_(float *f, float *g, float *h, float *ssmin, float *ssmax,
                        float *snr, float *csr, float *sn, float *cs) {
    const char eps_code = 'E';
    float f_value = *f;
    float f_abs = fabsf(f_value);
    float h_value = *h;
    float h_abs = fabsf(h_value);
    float g_value;
    float g_abs;
    float left_cos;
    float left_sin;
    float right_cos;
    float right_sin;
    float sign_value;
    int largest_index = 1;
    int swapped = (h_abs > f_abs);

    if (swapped) {
        float temp_value = f_value;
        float temp_abs = f_abs;

        largest_index = 3;
        f_value = h_value;
        h_value = temp_value;
        f_abs = h_abs;
        h_abs = temp_abs;
    }

    g_value = *g;
    g_abs = fabsf(g_value);

    if (g_abs == 0.0F) {
        *ssmin = h_abs;
        *ssmax = f_abs;
        left_cos = 1.0F;
        right_cos = 1.0F;
        left_sin = 0.0F;
        right_sin = 0.0F;
    } else {
        int g_is_small = 1;

        if (g_abs > f_abs) {
            largest_index = 2;
            if ((f_abs / g_abs) < slamch_(&eps_code)) {
                g_is_small = 0;
                *ssmax = g_abs;
                if (h_abs > 1.0F) {
                    *ssmin = f_abs / (g_abs / h_abs);
                } else {
                    *ssmin = (f_abs / g_abs) * h_abs;
                }
                left_cos = 1.0F;
                left_sin = h_value / g_value;
                right_sin = 1.0F;
                right_cos = f_value / g_value;
            }
        }

        if (g_is_small) {
            float difference = f_abs - h_abs;
            float scale_ratio = (difference == f_abs) ? 1.0F : (difference / f_abs);
            float g_over_f = g_value / f_value;
            float t_value = 2.0F - scale_ratio;
            float m_squared = g_over_f * g_over_f;
            float t_squared = t_value * t_value;
            float sum_term = sqrtf(t_squared + m_squared);
            float radius = (scale_ratio == 0.0F) ? fabsf(g_over_f) : sqrtf((scale_ratio * scale_ratio) + m_squared);
            float a_value = 0.5F * (sum_term + radius);
            float rotation_term;
            float normalization;

            *ssmin = h_abs / a_value;
            *ssmax = f_abs * a_value;

            if (m_squared == 0.0F) {
                if (scale_ratio == 0.0F) {
                    rotation_term = fb_signf(2.0F, f_value) * fb_signf(1.0F, g_value);
                } else {
                    rotation_term = (g_value / fb_signf(difference, f_value)) + (g_over_f / t_value);
                }
            } else {
                rotation_term =
                    ((g_over_f / (sum_term + t_value)) + (g_over_f / (radius + scale_ratio))) * (a_value + 1.0F);
            }

            normalization = sqrtf((rotation_term * rotation_term) + 4.0F);
            right_cos = 2.0F / normalization;
            right_sin = rotation_term / normalization;
            left_cos = (right_cos + (right_sin * g_over_f)) / a_value;
            left_sin = ((h_value / f_value) * right_sin) / a_value;
        }
    }

    if (swapped) {
        *cs = right_sin;
        *sn = right_cos;
        *csr = left_sin;
        *snr = left_cos;
    } else {
        *cs = left_cos;
        *sn = left_sin;
        *csr = right_cos;
        *snr = right_sin;
    }

    if (largest_index == 1) {
        sign_value = fb_signf(1.0F, *csr) * fb_signf(1.0F, *cs) * fb_signf(1.0F, *f);
    } else if (largest_index == 2) {
        sign_value = fb_signf(1.0F, *snr) * fb_signf(1.0F, *cs) * fb_signf(1.0F, *g);
    } else {
        sign_value = fb_signf(1.0F, *snr) * fb_signf(1.0F, *sn) * fb_signf(1.0F, *h);
    }

    *ssmax = fb_signf(*ssmax, sign_value);
    *ssmin = fb_signf(*ssmin, sign_value * fb_signf(1.0F, *f) * fb_signf(1.0F, *h));
}
