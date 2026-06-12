/* stol - Compute relative tolerance */
#include <math.h>

#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void stol_(float *a, float *eps, float *tol) {
    if (a == NULL || eps == NULL || tol == NULL) {
        return;
    }

    const float epsilon = fabsf(*eps);
    const float scaled = fabsf(*a) * epsilon;

    *tol = (scaled > epsilon) ? scaled : epsilon;
}
