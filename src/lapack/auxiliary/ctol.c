/* ctol - Compute relative tolerance for complex single values */
#include <math.h>

#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void ctol_(float *a_re, float *a_im, float *eps, float *tol) {
    if (a_re == NULL || a_im == NULL || eps == NULL || tol == NULL) {
        return;
    }

    const float epsilon = fabsf(*eps);
    const float magnitude = sqrtf((*a_re * *a_re) + (*a_im * *a_im));
    const float scaled = magnitude * epsilon;

    *tol = (scaled > epsilon) ? scaled : epsilon;
}
