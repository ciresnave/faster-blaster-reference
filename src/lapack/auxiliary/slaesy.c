#include <blas_reference.h>
#include <math.h>
LAPACK_AUX FBR_EXPORT void slaesy_(float *a, float *b, float *c, float *rt1, float *rt2, float *evscal, float *cs1, float *sn1) {
    float a_val = *a;
    float b_val = *b;
    float c_val = *c;
    float rt1_val;
    float rt2_val;
    float s_val;
    float t_val;
    float sn1_val;
    float scale;
    float tabs;

    if (b_val == 0.0F) {
        rt1_val = a_val;
        rt2_val = c_val;
        if (fabsf(rt1_val) < fabsf(rt2_val)) {
            float tmp = rt1_val;
            rt1_val = rt2_val;
            rt2_val = tmp;
            *cs1 = 0.0F;
            *sn1 = 1.0F;
        } else {
            *cs1 = 1.0F;
            *sn1 = 0.0F;
        }
        *rt1 = rt1_val;
        *rt2 = rt2_val;
        *evscal = 1.0F;
        return;
    }

    s_val = 0.5F * (a_val + c_val);
    t_val = 0.5F * (a_val - c_val);
    scale = fmaxf(fabsf(b_val), fabsf(t_val));
    if (scale > 0.0F) {
        float scaled_t = t_val / scale;
        float scaled_b = b_val / scale;
        t_val = scale * sqrtf((scaled_t * scaled_t) + (scaled_b * scaled_b));
    }

    rt1_val = s_val + t_val;
    rt2_val = s_val - t_val;
    if (fabsf(rt1_val) < fabsf(rt2_val)) {
        float tmp = rt1_val;
        rt1_val = rt2_val;
        rt2_val = tmp;
    }

    sn1_val = (rt1_val - a_val) / b_val;
    tabs = fabsf(sn1_val);
    if (tabs > 1.0F) {
        float inv_tabs = 1.0F / tabs;
        float scaled_sn1 = sn1_val * inv_tabs;
        t_val = tabs * sqrtf((inv_tabs * inv_tabs) + (scaled_sn1 * scaled_sn1));
    } else {
        t_val = sqrtf(1.0F + (sn1_val * sn1_val));
    }

    if (fabsf(t_val) >= 0.1F) {
        *evscal = 1.0F / t_val;
        *cs1 = *evscal;
        *sn1 = sn1_val * *evscal;
    } else {
        *evscal = 0.0F;
        *cs1 = 0.0F;
        *sn1 = 0.0F;
    }

    *rt1 = rt1_val;
    *rt2 = rt2_val;
}
