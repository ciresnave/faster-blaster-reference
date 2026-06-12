/**
 * @file ztoleq.c
 * @brief ZTOLEQ - Complex tolerance equality test (double)
 */

#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void ztoleq_(double *a_re, double *a_im, double *b_re,
                           double *b_im, double *eps, int *result) {
    if (!a_re || !a_im || !b_re || !b_im || !eps || !result) {
        return;
    }

    {
        const double a_mag = sqrt((*a_re * *a_re) + (*a_im * *a_im));
        const double b_mag = sqrt((*b_re * *b_re) + (*b_im * *b_im));
        const double diff_re = *a_re - *b_re;
        const double diff_im = *a_im - *b_im;
        const double diff_mag = sqrt((diff_re * diff_re) + (diff_im * diff_im));
        const double scale = fmax(fmax(a_mag, b_mag), 1.0);
        const double tol = fabs(*eps) * scale;

        *result = (diff_mag <= tol) ? 1 : 0;
    }
}
