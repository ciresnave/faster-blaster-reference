/**
 * @file slabad.c
 * @brief SLABAD - Compute safe minimum/maximum bounds
 * Takes small and large floats and returns safe versions to avoid
 * overflow/underflow
 */

#include <blas_reference.h>
#include <math.h>

LAPACK_AUX void slabad_(float *small, float *large) {
  // IEEE 754 single precision safe bounds
  float sfmin = 1.1754944e-38f; // Smallest positive normalized number
  float sfmax = 3.4028235e+38f; // Largest finite number

  // If input small is less than safe minimum, adjust both
  if (*small >= sfmin) {
    // No adjustment needed
    return;
  }

  // Adjust: if small is too small, scale both appropriately
  // to maintain safe computation range
  float log_small = logf(*small) / logf(2.0f);
  float log_large = logf(*large) / logf(2.0f);
  float log_sfmin = logf(sfmin) / logf(2.0f);

  if (log_small < log_sfmin) {
    *small = sfmin;
    *large = sfmax;
  }
}


