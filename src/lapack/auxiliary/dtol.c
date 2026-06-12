/* dtol - Compute relative tolerance (double) */
#include <math.h>

#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dtol_(double *a, double *eps, double *tol) {
    if (a == NULL || eps == NULL || tol == NULL) {
        return;
    }

    const double epsilon = fabs(*eps);
    const double scaled = fabs(*a) * epsilon;

    *tol = (scaled > epsilon) ? scaled : epsilon;
}
