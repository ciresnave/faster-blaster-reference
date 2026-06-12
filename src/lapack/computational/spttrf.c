/* spttrf - factorize tridiagonal matrix (single precision) */
#include <blas_reference.h>
LAPACK_KERNEL FBR_EXPORT void spttrf_(const int *n, float *d, float *e, int *info) {
  int nn = *n;
  *info = 0;

  if (nn < 0) {
      *info = -1;
      return;
  }

  if (nn == 0) {
      return;
  }

  if (d[0] <= 0.0F) {
      *info = 1;
      return;
  }

  for (int i = 0; i < nn - 1; i++) {
      if (d[i] <= 0.0F) {
          *info = i + 1;
          return;
      }

      e[i] /= d[i];
      d[i + 1] -= e[i] * e[i] * d[i];

      if (d[i + 1] <= 0.0F) {
          *info = i + 2;
          return;
      }
  }
}
