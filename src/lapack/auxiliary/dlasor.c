/**
 * @file dlasor.c
 * @brief DLASOR - Sort eigenvalues (double)
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void dlasor_(char *id, int *n, double *d, int *info) {
  *info = 0;
  if (*n <= 1)
    return;

  int inc = (*id == 'I' || *id == 'i');

  for (int i = 0; i < *n - 1; i++) {
    for (int j = 0; j < *n - i - 1; j++) {
      int swap = inc ? (d[j] > d[j + 1]) : (d[j] < d[j + 1]);
      if (swap) {
        double temp = d[j];
        d[j] = d[j + 1];
        d[j + 1] = temp;
      }
    }
  }
}


