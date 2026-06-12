/* dtoleq - Tolerance-based equality test (double) */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dtoleq_(double *a, double *b, double *eps, int *result) {
    if (!a || !b || !eps || !result) {
        return;
    }

    {
        const double eps_abs = fabs(*eps);
        const double diff = fabs(*a - *b);
        const double scale = fmax(fmax(fabs(*a), fabs(*b)), 1.0);
        const double tol = eps_abs * scale;

        *result = (diff <= tol) ? 1 : 0;
    }
}
