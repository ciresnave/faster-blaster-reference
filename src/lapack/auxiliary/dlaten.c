/* dlaten - Double precision tridiagonal test matrix */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlaten_(int *n, double *d, double *e, int *iseed,
                           double *work) {
  if (*n < 0)
    return;
  for (int i = 0; i < *n; i++) {
    d[i] = 1.0;
    if (i < *n - 1)
      e[i] = 0.5;
  }
}



