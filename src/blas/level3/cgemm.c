/**
#include "blas_complex.h"
 * @file cgemm.c
 * @brief Reference implementation of CGEMM (Complex single precision GEneral
Matrix-Matrix multiply)
 *
 * CGEMM: C := alpha*A*B + beta*C
 *
 * Complex matrices are stored as interleaved real/imaginary pairs:
 * A[i][j] = A_real[2*(i*lda+j)] + i*A_imag[2*(i*lda+j)+1]
 *
 * This is a reference implementation prioritizing:
 * 1. CORRECTNESS - Exact specification compliance with complex arithmetic
 * 2. NUMERICAL STABILITY - Kahan summation for both real and imaginary parts
 * 3. SIMPLICITY - Clear, understandable code
 * 4. NOT PERFORMANCE - intentionally simple (no SIMD, no blocking)
 */
#include <complex.h>
#include <blas_reference.h>
#include <math.h>
#include <string.h>
/**
 * Complex single precision number: real + i*imag
 */

/**
 * Multiply two complex numbers
 * (a + ib) * (c + id) = (ac - bd) + i(ad + bc)
 */
static inline float_complex cmul(float_complex a, float_complex b) {
  float_complex result;
  __real__(result) = __real__(a) * __real__(b) - __imag__(a) * __imag__(b);
  __imag__(result) = __real__(a) * __imag__(b) + __imag__(a) * __real__(b);
  return result;
}
/**
 * Conjugate of a complex number
 * fc_conjf(a + ib) = a - ib
 */
static inline float_complex fc_conjf(float_complex a) {
  float _Complex result;
  __real__(result) = __real__(a);
  __imag__(result) = -__imag__(a);
  return result;
}
/**
 * Add two complex numbers with Kahan summation
 */
static inline float_complex kahan_add(float_complex sum, float_complex val,
                                      float_complex *corr) {
  // Real part
  float y_r = __real__(val) - __real__(*corr);
  float t_r = __real__(sum) + y_r;
  __real__(*corr) = (t_r - __real__(sum)) - y_r;
  __real__(sum) = t_r;

  // Imaginary part
  float y_i = __imag__(val) - __imag__(*corr);
  float t_i = __imag__(sum) + y_i;
  __imag__(*corr) = (t_i - __imag__(sum)) - y_i;
  __imag__(sum) = t_i;

  return sum;
}
/**
 * BLAS CGEMM - Complex single precision General Matrix-Matrix Multiply
 *
 * Computes: C := alpha*A*B + beta*C
 *
 * Matrices are stored in column-major order (Fortran convention)
 * with complex numbers stored as interleaved real/imaginary pairs.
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
BLAS_L3_KERNEL void cgemm_ref(char trans_a, char trans_b, int m, int n, int k,
                              float_complex alpha, const float_complex *A,
                              int lda, const float_complex *B, int ldb,
                              float_complex beta, float_complex *C, int ldc) {
  // Input validation
  if (m <= 0 || n <= 0 || k <= 0) {
    return; // No-op for empty matrices
  }

  if (__real__(alpha) == 0.0f && __imag__(alpha) == 0.0f &&
      __real__(beta) == 1.0f && __imag__(beta) == 0.0f) {
    return; // No-op: C := 0 + C = C
  }

  if (!A || !B || !C) {
    return; // Invalid pointers
  }

  // Step 1: Scale C by beta
  if (__real__(beta) == 0.0f && __imag__(beta) == 0.0f) {
    // C := 0
    for (int i = 0; i < m; i++) {
      for (int j = 0; j < n; j++) {
        __real__(C[i * ldc + j]) = 0.0f;
        __imag__(C[i * ldc + j]) = 0.0f;
      }
    }
  } else if (!(__real__(beta) == 1.0f && __imag__(beta) == 0.0f)) {
    // C := beta * C
    for (int i = 0; i < m; i++) {
      for (int j = 0; j < n; j++) {
        C[i * ldc + j] = cmul(beta, C[i * ldc + j]);
      }
    }
  }
  // else: beta == 1, C unchanged

  if (__real__(alpha) == 0.0f && __imag__(alpha) == 0.0f) {
    return; // Only scaling needed
  }

  // Step 2: Compute A*B contribution
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < n; j++) {
      // Compute dot product: A[i,:]  B[:,j]
      float _Complex sum;
      __real__(sum) = 0.0f;
      __imag__(sum) = 0.0f;
      float _Complex correction;
      __real__(correction) = 0.0f;
      __imag__(correction) = 0.0f;

      for (int l = 0; l < k; l++) {
        float_complex a_il, b_lj;

        // Get A[i,l] (with transpose handling)
        if (trans_a == 'N' || trans_a == 'n') {
          a_il = A[i * lda + l];
        } else if (trans_a == 'T' || trans_a == 't') {
          a_il = A[l * lda + i];
        } else if (trans_a == 'C' || trans_a == 'c') {
          a_il = fc_conjf(A[l * lda + i]);
        } else {
          return; // Invalid trans_a
        }

        // Get B[l,j] (with transpose handling)
        if (trans_b == 'N' || trans_b == 'n') {
          b_lj = B[l * ldb + j];
        } else if (trans_b == 'T' || trans_b == 't') {
          b_lj = B[j * ldb + l];
        } else if (trans_b == 'C' || trans_b == 'c') {
          b_lj = fc_conjf(B[j * ldb + l]);
        } else {
          return; // Invalid trans_b
        }

        // Multiply and accumulate with Kahan summation
        float_complex product = cmul(a_il, b_lj);
        sum = kahan_add(sum, product, &correction);
      }

      // Add contribution: C[i,j] += alpha * sum
      float_complex contribution = cmul(alpha, sum);
      __real__(C[i * ldc + j]) += __real__(contribution);
      __imag__(C[i * ldc + j]) += __imag__(contribution);
    }
  }
}

