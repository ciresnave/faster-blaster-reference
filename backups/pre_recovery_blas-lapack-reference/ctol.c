/* ctol - Compute tolerance for complex arithmetic */
#include "blas_complex.h"
#include <math.h>
LAPACK_AUX void ctol_(float *a_re, float *a_im, float *eps, float *tol) {
  if (!a_re || !a_im || !eps || !tol) {
    *tol = 1.1920929e-07f; // Single precision epsilon
    return;
  }

  // Compute |a| = sqrt(a_re^2 + a_im^2)
  float a_abs = sqrtf((*a_re) * (*a_re) + (*a_im) * (*a_im));

  // tolerance = eps * |a|
  *tol = (*eps) * a_abs;

  // Ensure minimum tolerance
  float min_tol = (*eps);
  if (*tol < min_tol) {
    *tol = min_tol;
  }
}

// Magnitude of complex number
float mag = sqrtf((*a_re) * (*a_re) + (*a_im) * (*a_im));
*tol = mag * (*eps);
}


