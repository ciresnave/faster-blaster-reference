/**
 * @file dlasrt.c
 * @brief DLASRT - Sort numbers (double)
 * id: 'I' = increasing, 'D' = decreasing
 */

#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dlasrt_(const char *id, const int *n, double *d, int *info) {
  *info = 0;
  if (*id != 'I' && *id != 'i' && *id != 'D' && *id != 'd') {
      *info = -1;
      return;
  }
  if (*n < 0) {
      *info = -2;
      return;
  }
  if (*n <= 1) {
      return;
  }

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
