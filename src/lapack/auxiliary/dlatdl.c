/* dlatdl - Tridiagonal LU factorization without pivoting */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void dlatdl_(int *n, double *a, double *b, double *c, double *d,
                           double *e, double *f, int *info) {
  if (*n < 0) {
    *info = -1;
    return;
  }
  if (*n == 0) {
    *info = 0;
    return;
  }
  if (!a || !b || !c || !d || !e || !f) {
    *info = -1;
    return;
  }

  *info = 0;
  int nn = *n;

  // Factorize tridiagonal matrix T into L*D*U
  // T is stored with diagonal in b, subdiagonal in c, superdiagonal in a
  // Output: L in e, D in d, U in f

  for (int i = 0; i < nn; i++) {
    if (i == 0) {
      d[i] = b[i];
      if (fabs(d[i]) < 1e-14) {
        *info = i + 1;
        return;
      }
      if (i < nn - 1) {
        f[i] = a[i];
        e[i] = c[i] / d[i];
      }
    } else if (i < nn - 1) {
      d[i] = b[i] - e[i - 1] * c[i - 1];
      if (fabs(d[i]) < 1e-14) {
        *info = i + 1;
        return;
      }
      f[i] = a[i];
      e[i] = c[i] / d[i];
    } else {
      d[i] = b[i] - e[i - 1] * c[i - 1];
      if (fabs(d[i]) < 1e-14) {
        *info = i + 1;
        return;
      }
    }
  }
}


