/**
 * @file ztol.c
 * @brief ZTOL - Complex tolerance (double)
 */

#include <math.h>

#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void ztol_(double *a_re, double *a_im, double *eps, double *tol) {
    if (a_re == NULL || a_im == NULL || eps == NULL || tol == NULL) {
        return;
    }

    const double epsilon = fabs(*eps);
    const double magnitude = sqrt((*a_re * *a_re) + (*a_im * *a_im));
    const double scaled = magnitude * epsilon;

    *tol = (scaled > epsilon) ? scaled : epsilon;
}
