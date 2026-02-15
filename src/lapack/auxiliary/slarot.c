/**
 * @file slarot.c
 * @brief SLAROT - Apply plane rotation to vectors
 * Applies Givens rotation to vectors stored in rows/columns
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void slarot_(int *lplr, int *lpmtr, int *nrot, int *lda, float *a,
                           int *xl, int *xr, float *c, float *s) {
  if (*nrot <= 0)
    return;

  int left = (*lplr != 0);
  int leftright = (*lpmtr != 0);
  int n = *nrot;

  if (left) {
    // Rotation with left extra element
    for (int i = 0; i < n; i++) {
      float temp = (*c) * (*xl) + (*s) * a[i];
      a[i] = (*c) * a[i] - (*s) * (*xl);
      *xl = temp;
    }
  }

  if (leftright) {
    // Apply rotation to consecutive elements
    for (int i = 0; i < n - 1; i++) {
      float temp = (*c) * a[i] + (*s) * a[i + 1];
      a[i + 1] = (*c) * a[i + 1] - (*s) * a[i];
      a[i] = temp;
    }
  }

  if (xr != 0) {
    // Rotation with right extra element
    float temp = (*c) * a[n - 1] + (*s) * (*xr);
    *xr = (*c) * (*xr) - (*s) * a[n - 1];
    a[n - 1] = temp;
  }
}


