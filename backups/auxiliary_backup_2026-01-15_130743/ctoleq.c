/**
#include "blas_complex.h"
 * @file ctoleq.c
 * @brief CTOLEQ - Complex tolerance equality test
 * Tests if two complex numbers are equal within tolerance
 */
#include <math.h>
LAPACK_AUX void ctoleq_(float *a_re, float *a_im, float *b_re, float *b_im,
                           float *eps, int *result) {
  if (!a_re || !a_im || !b_re || !b_im || !eps || !result)
    return;

  float diff_re = *a_re - *b_re;
  float diff_im = *a_im - *b_im;
  float diff_mag = sqrtf(diff_re * diff_re + diff_im * diff_im);

  *result = (diff_mag < *eps) ? 1 : 0;
}


