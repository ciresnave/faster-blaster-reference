/**
 * @file ztoleq.c
 * @brief ZTOLEQ - Complex equality test (double)
 */

#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void ztoleq_(double *a_re, double *a_im, double *b_re,
                           double *b_im, double *eps, int *result) {
  if (!a_re || !a_im || !b_re || !b_im || !eps || !result)
    return;

  double diff_re = *a_re - *b_re;
  double diff_im = *a_im - *b_im;
  double diff_mag = sqrt(diff_re * diff_re + diff_im * diff_im);

  *result = (diff_mag < *eps) ? 1 : 0;
}


