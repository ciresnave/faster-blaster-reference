/**
#include "blas_complex.h"
 * @file csymm.c
 * @brief CSYMM: C := alpha*A*B + beta*C (symmetric)
 */
#include <complex.h>
#include <blas_reference.h>

static inline float_complex cmul_f(float_complex a, float_complex b) {
  return (float_complex){__real__(a) * __real__(b) - __imag__(a) * __imag__(b),
                         __real__(a) * __imag__(b) + __imag__(a) * __real__(b)};
}
static inline float_complex cadd_f(float_complex a, float_complex b) {
  return (float_complex){__real__(a) + __real__(b), __imag__(a) + __imag__(b)};
}
BLAS_L3_KERNEL void csymm_ref(char side, char uplo, int m, int n,
                              float_complex alpha, const float_complex *A,
                              int lda, const float_complex *B, int ldb,
                              float_complex beta, float_complex *C, int ldc) {
  if (m <= 0 || n <= 0)
    return;
  for (int j = 0; j < n; j++) {
    for (int i = 0; i < m; i++) {
      float _Complex sum;
      __real__(sum) = 0.0f;
      __imag__(sum) = 0.0f;
      int k_dim = (side == 'L' || side == 'l') ? m : n;
      for (int k = 0; k < k_dim; k++) {
        if (side == 'L' || side == 'l') {
          sum = cadd_f(sum, cmul_f(A[i + k * lda], B[k + j * ldb]));
        } else {
          sum = cadd_f(sum, cmul_f(B[i + k * ldb], A[k + j * lda]));
        }
      }
      C[i + j * ldc] = cadd_f(cmul_f(beta, C[i + j * ldc]), cmul_f(alpha, sum));
    }
  }
}

