/**
 * @file dlara.c
 * @brief DLARA - Apply elementary reflector from both sides (double)
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void dlara_(int *itype, int *n, double *a, int *lda, double *b,
                          double *tau, double *c, double *vjp, double *work,
                          double *rcond) {
  if (*n <= 0)
    return;

  double one = 1.0;
  double zero = 0.0;

  if (*itype == 1) {
    for (int j = 0; j < *n; j++) {
      double temp = zero;
      for (int i = 0; i < *n; i++) {
        temp += b[i] * a[i + j * (*lda)];
      }
      temp = temp * (*tau);
      for (int i = 0; i < *n; i++) {
        a[i + j * (*lda)] -= b[i] * temp;
      }
    }
  } else {
    for (int i = 0; i < *n; i++) {
      double temp = zero;
      for (int j = 0; j < *n; j++) {
        temp += a[i + j * (*lda)] * b[j];
      }
      temp = temp * (*tau);
      for (int j = 0; j < *n; j++) {
        a[i + j * (*lda)] -= temp * b[j];
      }
    }
  }
}


