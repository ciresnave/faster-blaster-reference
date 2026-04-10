/**
 * @file dlasv2.c
 * @brief DLASV2 - Compute SVD of 2x2 upper triangular matrix (double)
 *
 * Computes the singular value decomposition of a 2-by-2 upper triangular matrix:
 *   [ cs  -sn ] [  f  g  ] [ csr  snr ] = [ ssmax     0   ]
 *   [ sn   cs ] [  0  h  ] [-snr  csr ]   [     0  ssmin  ]
 */
#include <blas_reference.h>
#include <math.h>

extern double dlamch_(const char *cmach);

static double fb_signd(double magnitude, double sign_source) {
    return (sign_source < 0.0) ? -fabs(magnitude) : fabs(magnitude);
}

LAPACK_AUX FBR_EXPORT void dlasv2_(double *f, double *g, double *h, double *ssmin, double *ssmax,
                        double *snr, double *csr, double *sn, double *cs) {
    const char eps_code = 'E';
    double f_value = *f;
    double f_abs = fabs(f_value);
    double h_value = *h;
    double h_abs = fabs(h_value);
    double g_value;
    double g_abs;
    double left_cos;
    double left_sin;
    double right_cos;
    double right_sin;
    double sign_value;
    int largest_index = 1;
    int swapped = (h_abs > f_abs);

    if (swapped) {
        double temp_value = f_value;
        double temp_abs = f_abs;

        largest_index = 3;
        f_value = h_value;
        h_value = temp_value;
        f_abs = h_abs;
        h_abs = temp_abs;
    }

    g_value = *g;
    g_abs = fabs(g_value);

    if (g_abs == 0.0) {
        *ssmin = h_abs;
        *ssmax = f_abs;
        left_cos = 1.0;
        right_cos = 1.0;
        left_sin = 0.0;
        right_sin = 0.0;
    } else {
        int g_is_small = 1;

        if (g_abs > f_abs) {
            largest_index = 2;
            if ((f_abs / g_abs) < dlamch_(&eps_code)) {
                g_is_small = 0;
                *ssmax = g_abs;
                if (h_abs > 1.0) {
                    *ssmin = f_abs / (g_abs / h_abs);
                } else {
                    *ssmin = (f_abs / g_abs) * h_abs;
                }
                left_cos = 1.0;
                left_sin = h_value / g_value;
                right_sin = 1.0;
                right_cos = f_value / g_value;
            }
        }

        if (g_is_small) {
            double difference = f_abs - h_abs;
            double scale_ratio = (difference == f_abs) ? 1.0 : (difference / f_abs);
            double g_over_f = g_value / f_value;
            double t_value = 2.0 - scale_ratio;
            double m_squared = g_over_f * g_over_f;
            double t_squared = t_value * t_value;
            double sum_term = sqrt(t_squared + m_squared);
            double radius = (scale_ratio == 0.0) ? fabs(g_over_f) : sqrt((scale_ratio * scale_ratio) + m_squared);
            double a_value = 0.5 * (sum_term + radius);
            double rotation_term;
            double normalization;

            *ssmin = h_abs / a_value;
            *ssmax = f_abs * a_value;

            if (m_squared == 0.0) {
                if (scale_ratio == 0.0) {
                    rotation_term = fb_signd(2.0, f_value) * fb_signd(1.0, g_value);
                } else {
                    rotation_term = (g_value / fb_signd(difference, f_value)) + (g_over_f / t_value);
                }
            } else {
                rotation_term =
                    ((g_over_f / (sum_term + t_value)) + (g_over_f / (radius + scale_ratio))) * (a_value + 1.0);
            }

            normalization = sqrt((rotation_term * rotation_term) + 4.0);
            right_cos = 2.0 / normalization;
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
        sign_value = fb_signd(1.0, *csr) * fb_signd(1.0, *cs) * fb_signd(1.0, *f);
    } else if (largest_index == 2) {
        sign_value = fb_signd(1.0, *snr) * fb_signd(1.0, *cs) * fb_signd(1.0, *g);
    } else {
        sign_value = fb_signd(1.0, *snr) * fb_signd(1.0, *sn) * fb_signd(1.0, *h);
    }

    *ssmax = fb_signd(*ssmax, sign_value);
    *ssmin = fb_signd(*ssmin, sign_value * fb_signd(1.0, *f) * fb_signd(1.0, *h));
}
