/**
 * @file dgemm.c
 * @brief Reference implementation of DGEMM (Double precision GEneral Matrix-Matrix multiply)
 *
 * DGEMM: C := alpha*A*B + beta*C
 *
 * This is a reference implementation prioritizing:
 * 1. CORRECTNESS - Exact specification compliance
 * 2. NUMERICAL STABILITY - Kahan summation with double precision
 * 3. SIMPLICITY - Clear, understandable code
 * 4. NOT PERFORMANCE - intentionally simple (no SIMD, no blocking)
 *
 * Double precision provides ~15-17 decimal digits of accuracy
 * compared to ~7 digits for single precision.
 */

#include <blas_reference.h>
#include <string.h>

static int gemm_trans_valid(char trans) {
    return trans == 'N' || trans == 'n' || trans == 'T' || trans == 't' || trans == 'C' || trans == 'c';
}

/**
 * BLAS DGEMM - Double precision General Matrix-Matrix Multiply
 *
 * Computes: C := alpha*A*B + beta*C
 *
 * @param trans_a 'N' (no transpose), 'T' (transpose), 'C' (conjugate transpose)
 * @param trans_b 'N' (no transpose), 'T' (transpose), 'C' (conjugate transpose)
 * @param m Number of rows of matrices A and C
 * @param n Number of columns of matrices B and C
 * @param k Number of columns of A and rows of B
 * @param alpha Scaling factor for A*B
 * @param A Matrix A (lda × k if trans_a='N', else lda × m)
 * @param lda Leading dimension of A (>= max(1, m or k))
 * @param B Matrix B (ldb × n if trans_b='N', else ldb × k)
 * @param ldb Leading dimension of B (>= max(1, k or n))
 * @param beta Scaling factor for C
 * @param C Matrix C (ldc × n), UPDATED IN PLACE
 * @param ldc Leading dimension of C (>= max(1, m))
 */
BLAS_L3_KERNEL
void dgemm_ref(
    char trans_a, char trans_b,
    int m, int n, int k,
    double alpha,
    const double *A, int lda,
    const double *B, int ldb,
    double beta,
    double *C, int ldc)
{
    // Input validation
    if (m <= 0 || n <= 0 || !C) {
        return; // No-op for empty output or invalid destination
    }

    if (!gemm_trans_valid(trans_a) || !gemm_trans_valid(trans_b) || ldc < m) {
        return; // Invalid operation or unsafe output stride
    }

    if (alpha == 0.0 && beta == 1.0) {
        return;  // No-op: C := 0 + C = C
    }

    // Step 1: Scale C by beta (or zero if beta=0)
    // C is column-major: element (i,j) is at C[i + j*ldc]
    if (beta == 0.0) {
        // C := 0
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                C[i + (j * ldc)] = 0.0;
            }
        }
    } else if (beta != 1.0) {
        // C := beta * C
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                C[i + (j * ldc)] *= beta;
            }
        }
    }
    // else: beta == 1.0, C unchanged

    if (k <= 0 || alpha == 0.0) {
        return;  // Only scaling needed
    }

    if (!A || !B || lda < ((trans_a == 'N' || trans_a == 'n') ? m : k) ||
        ldb < ((trans_b == 'N' || trans_b == 'n') ? k : n)) {
        return; // Invalid input matrices for multiplication path
    }

    // Step 2: Compute op(A)*op(B) contribution using Kahan summation
    // Column-major storage: A(i,l) = A[i + l*lda], B(l,j) = B[l + j*ldb]
    for (int j = 0; j < n; j++) {
        for (int i = 0; i < m; i++) {
            // Compute dot product: op(A)[i,:] · op(B)[:,j]
            // Using Kahan summation for improved accuracy

            double sum = 0.0;
            double correction = 0.0;  // Kahan summation correction term
            
            for (int l = 0; l < k; l++) {
                // Get matrix elements, handling transposes (column-major)
                double a_il, b_lj;
                
                if (trans_a == 'N' || trans_a == 'n') {
                    a_il = A[i + (l * lda)]; // A(i,l) col-major
                } else if (trans_a == 'T' || trans_a == 't') {
                    a_il = A[l + (i * lda)]; // A^T(i,l) = A(l,i) col-major
                } else if (trans_a == 'C' || trans_a == 'c') {
                    // Conjugate transpose - for real doubles, same as transpose
                    a_il = A[l + (i * lda)];
                } else {
                    return;  // Invalid trans_a
                }
                
                if (trans_b == 'N' || trans_b == 'n') {
                    b_lj = B[l + (j * ldb)]; // B(l,j) col-major
                } else if (trans_b == 'T' || trans_b == 't') {
                    b_lj = B[j + (l * ldb)]; // B^T(l,j) = B(j,l) col-major
                } else if (trans_b == 'C' || trans_b == 'c') {
                    // Conjugate transpose - for real doubles, same as transpose
                    b_lj = B[j + (l * ldb)];
                } else {
                    return;  // Invalid trans_b
                }
                
                // Kahan summation: accurate accumulation
                double product = a_il * b_lj;
                double y = product - correction;         // Subtract correction
                double t = sum + y;                      // Try to add
                correction = (t - sum) - y;              // Update correction
                sum = t;                                 // Update sum
            }

            // Add contribution: C(i,j) += alpha * sum  [col-major]
            double contribution = alpha * sum;
            double y = contribution - correction;
            double t = C[i + (j * ldc)] + y;
            C[i + (j * ldc)] = t;
        }
    }
}
