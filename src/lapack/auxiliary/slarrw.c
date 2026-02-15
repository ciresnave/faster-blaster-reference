/* slarrw - Compute error bounds for eigenvalue window (single precision)
 * Estimates error bounds from tridiagonal structure */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void slarrw_(int *n, float *d, float *l, float *ld2, int *m,
                           float *w, float *werr, int *info) {
  int nn = *n;
  int mm = *m;

  *info = 0;
  if (nn <= 0) {
    return;
  }

  // Compute error bounds from tridiagonal structure
  for (int i = 0; i < mm; i++) {
    float err = 0.0f;

    // Error contribution from off-diagonal elements
    if (i > 0)
      err += fabsf(l[i - 1]);
    if (i < nn - 1)
      err += fabsf(l[i]);

    // Scale by machine precision
    werr[i] = err * 1e-7f;
  }
}


