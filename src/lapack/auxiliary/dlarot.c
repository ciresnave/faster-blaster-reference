/**
 * @file dlarot.c
 * @brief DLAROT - Apply plane rotation (double)
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void dlarot_(int *lplr, int *lpmtr, int *nrot, int *lda,
                           double *a, int *xl, int *xr, double *c, double *s) {
  if (*nrot <= 0)
    return;

  int left = (*lplr != 0);
  int leftright = (*lpmtr != 0);
  int n = *nrot;

  if (left) {
    for (int i = 0; i < n; i++) {
      double temp = (*c) * (*((double *)xl)) + (*s) * a[i];
      a[i] = (*c) * a[i] - (*s) * (*((double *)xl));
      *((double *)xl) = temp;
    }
  }

  if (leftright) {
    for (int i = 0; i < n - 1; i++) {
      double temp = (*c) * a[i] + (*s) * a[i + 1];
      a[i + 1] = (*c) * a[i + 1] - (*s) * a[i];
      a[i] = temp;
    }
  }

  if (xr != 0) {
    double temp = (*c) * a[n - 1] + (*s) * (*((double *)xr));
    *((double *)xr) = (*c) * (*((double *)xr)) - (*s) * a[n - 1];
    a[n - 1] = temp;
  }
}


