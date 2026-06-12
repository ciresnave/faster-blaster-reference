/* ctoleq - Complex tolerance-based equality test */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void ctoleq_(float *a_re, float *a_im, float *b_re, float *b_im, float *eps, int *result) {
    if (!a_re || !a_im || !b_re || !b_im || !eps || !result) {
        return;
    }

    {
        const float a_mag = sqrtf((*a_re * *a_re) + (*a_im * *a_im));
        const float b_mag = sqrtf((*b_re * *b_re) + (*b_im * *b_im));
        const float diff_re = *a_re - *b_re;
        const float diff_im = *a_im - *b_im;
        const float diff_mag = sqrtf((diff_re * diff_re) + (diff_im * diff_im));
        const float scale = fmaxf(fmaxf(a_mag, b_mag), 1.0F);
        const float tol = fabsf(*eps) * scale;

        *result = (diff_mag <= tol) ? 1 : 0;
    }
}
