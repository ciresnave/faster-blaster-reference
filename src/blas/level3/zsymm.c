/**
#include "blas_complex.h"
 * @file zsymm.c
 * @brief ZSYMM: C := alpha*A*B + beta*C (symmetric)
 */
#include <complex.h>
#include <blas_reference.h>

static inline double_complex cmul_d(double_complex a, double_complex b) {
  return (double_complex){__real__(a) * __real__(b) - __imag__(a) * __imag__(b),
                          __real__(a) * __imag__(b) +
                              __imag__(a) * __real__(b)};
}
static inline double_complex cadd_d(double_complex a, double_complex b) {
  return (double_complex){__real__(a) + __real__(b), __imag__(a) + __imag__(b)};
}
BLAS_L3_KERNEL void zsymm_ref(char side, char uplo, int m, int n,
                              double_complex alpha, const double_complex *A,
                              int lda, const double_complex *B, int ldb,
                              double_complex beta, double_complex *C, int ldc) {
  if (m <= 0 || n <= 0)
    return;
  for (int j = 0; j < n; j++) {
    for (int i = 0; i < m; i++) {
      double _Complex sum;
      __real__(sum) = 0.0;
      __imag__(sum) = 0.0;
      int k_dim = (side == 'L' || side == 'l') ? m : n;
      for (int k = 0; k < k_dim; k++) {
        if (side == 'L' || side == 'l') {
          sum = cadd_d(sum, cmul_d(A[i + k * lda], B[k + j * ldb]));
        } else {
          sum = cadd_d(sum, cmul_d(B[i + k * ldb], A[k + j * lda]));
        }
      }
      C[i + j * ldc] = cadd_d(cmul_d(beta, C[i + j * ldc]), cmul_d(alpha, sum));
    }
  }
}

