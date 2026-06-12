/* stoleq - Tolerance-based equality test */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void stoleq_(float *a, float *b, float *eps, int *result) {
    if (!a || !b || !eps || !result) {
        return;
    }

    {
        const float eps_abs = fabsf(*eps);
        const float diff = fabsf(*a - *b);
        const float scale = fmaxf(fmaxf(fabsf(*a), fabsf(*b)), 1.0F);
        const float tol = eps_abs * scale;

        *result = (diff <= tol) ? 1 : 0;
    }
}
