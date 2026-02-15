/**
 * @file dlabad.c
 * @brief DLABAD - Compute safe minimum/maximum bounds (double)
 * Takes small and large doubles and returns safe versions to avoid
 * overflow/underflow
 */

#include <blas_reference.h>
#include <math.h>

LAPACK_AUX void dlabad_(double *small, double *large) {
  double sfmin = 2.2250738585072014e-308; // Smallest positive normalized
  double sfmax = 1.7976931348623157e+308; // Largest finite number

  if (*small >= sfmin) {
    return;
  }

  double log_small = log(*small) / log(2.0);
  double log_large = log(*large) / log(2.0);
  double log_sfmin = log(sfmin) / log(2.0);

  if (log_small < log_sfmin) {
    *small = sfmin;
    *large = sfmax;
  }
}


