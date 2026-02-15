/**
 * @file slara.c
 * @brief SLARA - Apply elementary reflector from both sides
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void slara_(int *itype, int *n, float *a, int *lda, float *b,
                          float *tau, float *c, float *vjp, float *work,
                          float *rcond) {
  if (*n <= 0)
    return;

  // Simplified implementation for elementary reflector application
  // In full LAPACK, this handles various transformation types

  float one = 1.0f;
  float zero = 0.0f;

  if (*itype == 1) {
    // Type 1: Apply H from left: A := (I - tau*v*v')*A
    for (int j = 0; j < *n; j++) {
      float temp = zero;
      for (int i = 0; i < *n; i++) {
        temp += b[i] * a[i + j * (*lda)];
      }
      temp = temp * (*tau);
      for (int i = 0; i < *n; i++) {
        a[i + j * (*lda)] -= b[i] * temp;
      }
    }
  } else {
    // Type 2: Apply H from right: A := A*(I - tau*v*v')
    for (int i = 0; i < *n; i++) {
      float temp = zero;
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


