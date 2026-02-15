/* zladiv - Complex division with scaling to avoid overflow */
#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zladiv_(double *x_re, double *x_im, double *y_re,
                           double *y_im, double *res_re, double *res_im) {
  if (!x_re || !x_im || !y_re || !y_im || !res_re || !res_im)
    return;

  double a = *x_re, b = *x_im;
  double c = *y_re, d = *y_im;

  // Compute (a+bi) / (c+di) using Smith's algorithm to avoid overflow
  double abs_c = fabs(c);
  double abs_d = fabs(d);

  if (abs_c == 0.0 && abs_d == 0.0) {
    // Division by zero
    *res_re = 0.0;
    *res_im = 0.0;
    return;
  }

  if (abs_c >= abs_d) {
    // Scale by c
    double ratio = d / c;
    double denom = c + d * ratio;
    *res_re = (a + b * ratio) / denom;
    *res_im = (b - a * ratio) / denom;
  } else {
    // Scale by d
    double ratio = c / d;
    double denom = d + c * ratio;
    *res_re = (a * ratio + b) / denom;
    *res_im = (b * ratio - a) / denom;
  }
}


