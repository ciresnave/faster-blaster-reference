#include <blas_reference.h>
#include <math.h>
LAPACK_AUX FBR_EXPORT void dlaesy_(double *a, double *b, double *c, double *rt1, double *rt2, double *evscal, double *cs1,
                        double *sn1) {
    double a_val = *a;
    double b_val = *b;
    double c_val = *c;
    double rt1_val;
    double rt2_val;
    double s_val;
    double t_val;
    double sn1_val;
    double scale;
    double tabs;

    if (b_val == 0.0) {
        rt1_val = a_val;
        rt2_val = c_val;
        if (fabs(rt1_val) < fabs(rt2_val)) {
            double tmp = rt1_val;
            rt1_val = rt2_val;
            rt2_val = tmp;
            *cs1 = 0.0;
            *sn1 = 1.0;
        } else {
            *cs1 = 1.0;
            *sn1 = 0.0;
        }
        *rt1 = rt1_val;
        *rt2 = rt2_val;
        *evscal = 1.0;
        return;
    }

    s_val = 0.5 * (a_val + c_val);
    t_val = 0.5 * (a_val - c_val);
    scale = fmax(fabs(b_val), fabs(t_val));
    if (scale > 0.0) {
        double scaled_t = t_val / scale;
        double scaled_b = b_val / scale;
        t_val = scale * sqrt((scaled_t * scaled_t) + (scaled_b * scaled_b));
    }

    rt1_val = s_val + t_val;
    rt2_val = s_val - t_val;
    if (fabs(rt1_val) < fabs(rt2_val)) {
        double tmp = rt1_val;
        rt1_val = rt2_val;
        rt2_val = tmp;
    }

    sn1_val = (rt1_val - a_val) / b_val;
    tabs = fabs(sn1_val);
    if (tabs > 1.0) {
        double inv_tabs = 1.0 / tabs;
        double scaled_sn1 = sn1_val * inv_tabs;
        t_val = tabs * sqrt((inv_tabs * inv_tabs) + (scaled_sn1 * scaled_sn1));
    } else {
        t_val = sqrt(1.0 + (sn1_val * sn1_val));
    }

    if (fabs(t_val) >= 0.1) {
        *evscal = 1.0 / t_val;
        *cs1 = *evscal;
        *sn1 = sn1_val * *evscal;
    } else {
        *evscal = 0.0;
        *cs1 = 0.0;
        *sn1 = 0.0;
    }

    *rt1 = rt1_val;
    *rt2 = rt2_val;
}
