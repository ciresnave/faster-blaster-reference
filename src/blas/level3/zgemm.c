/**
#include "blas_complex.h"
 * @file zgemm.c
 * @brief Reference implementation of ZGEMM (Complex double precision GEneral
Matrix-Matrix multiply)
 *
 * ZGEMM: C := alpha*A*B + beta*C
 *
 * Complex matrices are stored as interleaved real/imaginary pairs:
 * A[i][j] = A_real[i*lda+j] + i*A_imag[i*lda+j] (stored in structure)
 *
 * This is a reference implementation with highest precision:
 * 1. CORRECTNESS - Exact specification compliance with complex arithmetic
 * 2. NUMERICAL STABILITY - Kahan summation with double precision
 * 3. SIMPLICITY - Clear, understandable code
 * 4. NOT PERFORMANCE - intentionally simple (no SIMD, no blocking)
 *
 * Double precision provides ~15-17 decimal digits of accuracy for each
component.
 */
#include <complex.h>
#include <blas_reference.h>
#include <math.h>
#include <string.h>
/**
 * Complex double precision number: real + i*imag
 */

/**
 * Multiply two complex numbers
 * (a + ib) * (c + id) = (ac - bd) + i(ad + bc)
 */
static inline double_complex cmul(double_complex a, double_complex b) {
  double_complex result;
  __real__(result) = __real__(a) * __real__(b) - __imag__(a) * __imag__(b);
  __imag__(result) = __real__(a) * __imag__(b) + __imag__(a) * __real__(b);
  return result;
}
/**
 * Conjugate of a complex number
 * dc_conj(a + ib) = a - ib
 */
static inline double_complex dc_conj(double_complex a) {
  double _Complex result;
  __real__(result) = __real__(a);
  __imag__(result) = -__imag__(a);
  return result;
}
/**
 * Add two complex numbers with Kahan summation
 */
static inline double_complex kahan_add(double_complex sum, double_complex val,
                                       double_complex *corr) {
  // Real part
  double y_r = __real__(val) - __real__(*corr);
  double t_r = __real__(sum) + y_r;
  __real__(*corr) = (t_r - __real__(sum)) - y_r;
  __real__(sum) = t_r;

  // Imaginary part
  double y_i = __imag__(val) - __imag__(*corr);
  double t_i = __imag__(sum) + y_i;
  __imag__(*corr) = (t_i - __imag__(sum)) - y_i;
  __imag__(sum) = t_i;

  return sum;
}
/**
 * BLAS ZGEMM - Complex double precision General Matrix-Matrix Multiply
 *
 * Computes: C := alpha*A*B + beta*C
 *
 * Matrices are stored in column-major order (Fortran convention)
 * with complex numbers stored as structures containing real and imaginary
 * parts.
 *
 * @param trans_a 'N' (no transpose), 'T' (transpose), 'C' (conjugate transpose)
 * @param trans_b 'N' (no transpose), 'T' (transpose), 'C' (conjugate transpose)
 * @param m Number of rows of matrices A and C
 * @param n Number of columns of matrices B and C
 * @param k Number of columns of A and rows of B
 * @param alpha Scaling factor for A*B (complex)
 * @param A Matrix A (lda  k if trans_a='N', else lda  m)
 * @param lda Leading dimension of A
 * @param B Matrix B (ldb  n if trans_b='N', else ldb  k)
 * @param ldb Leading dimension of B
 * @param beta Scaling factor for C (complex)
 * @param C Matrix C (ldc  n), UPDATED IN PLACE
 * @param ldc Leading dimension of C
 */
BLAS_L3_KERNEL void zgemm_ref(char trans_a, char trans_b, int m, int n, int k,
                              double_complex alpha, const double_complex *A,
                              int lda, const double_complex *B, int ldb,
                              double_complex beta, double_complex *C, int ldc) {
  // Input validation
  if (m <= 0 || n <= 0 || k <= 0) {
    return; // No-op for empty matrices
  }

  if (__real__(alpha) == 0.0 && __imag__(alpha) == 0.0 &&
      __real__(beta) == 1.0 && __imag__(beta) == 0.0) {
    return; // No-op: C := 0 + C = C
  }

  if (!A || !B || !C) {
    return; // Invalid pointers
  }

  // Step 1: Scale C by beta
  if (__real__(beta) == 0.0 && __imag__(beta) == 0.0) {
    // C := 0
    for (int i = 0; i < m; i++) {
      for (int j = 0; j < n; j++) {
        __real__(C[i * ldc + j]) = 0.0;
        __imag__(C[i * ldc + j]) = 0.0;
      }
    }
  } else if (!(__real__(beta) == 1.0 && __imag__(beta) == 0.0)) {
    // C := beta * C
    for (int i = 0; i < m; i++) {
      for (int j = 0; j < n; j++) {
        C[i * ldc + j] = cmul(beta, C[i * ldc + j]);
      }
    }
  }
  // else: beta == 1, C unchanged

  if (__real__(alpha) == 0.0 && __imag__(alpha) == 0.0) {
    return; // Only scaling needed
  }

  // Step 2: Compute A*B contribution with maximum precision
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < n; j++) {
      // Compute dot product: A[i,:]  B[:,j]
      double _Complex sum;
      __real__(sum) = 0.0;
      __imag__(sum) = 0.0;
      double _Complex correction;
      __real__(correction) = 0.0;
      __imag__(correction) = 0.0;

      for (int l = 0; l < k; l++) {
        double_complex a_il, b_lj;

        // Get A[i,l] (with transpose handling)
        if (trans_a == 'N' || trans_a == 'n') {
          a_il = A[i * lda + l];
        } else if (trans_a == 'T' || trans_a == 't') {
          a_il = A[l * lda + i];
        } else if (trans_a == 'C' || trans_a == 'c') {
          a_il = dc_conj(A[l * lda + i]);
        } else {
          return; // Invalid trans_a
        }

        // Get B[l,j] (with transpose handling)
        if (trans_b == 'N' || trans_b == 'n') {
          b_lj = B[l * ldb + j];
        } else if (trans_b == 'T' || trans_b == 't') {
          b_lj = B[j * ldb + l];
        } else if (trans_b == 'C' || trans_b == 'c') {
          b_lj = dc_conj(B[j * ldb + l]);
        } else {
          return; // Invalid trans_b
        }

        // Multiply and accumulate with Kahan summation
        double_complex product = cmul(a_il, b_lj);
        sum = kahan_add(sum, product, &correction);
      }

      // Add contribution: C[i,j] += alpha * sum
      double_complex contribution = cmul(alpha, sum);
      __real__(C[i * ldc + j]) += __real__(contribution);
      __imag__(C[i * ldc + j]) += __imag__(contribution);
    }
  }
}

