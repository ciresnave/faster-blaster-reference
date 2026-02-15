/* spotf2 - Cholesky factorization (level 2, single precision)
 * Computes Cholesky factorization of symmetric positive definite matrix
 * A = L * L^T (lower) or A = U^T * U (upper) */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL void spotf2_(const int *m, const int *n, float *A, const int *lda, float *work,
             const int *lwork, int *info) {
  int nn = *n;
  int lda_val = *lda;

  *info = 0;
  if (nn <= 0)
    return;

  // Assume lower triangular (L * L^T)
  for (int j = 0; j < nn; j++) {
    // Compute A[j,j] = sqrt(A[j,j] - sum(A[j,k]^2 for k<j))
    float sum = 0.0f;
    for (int k = 0; k < j; k++) {
      float val = A[j + k * lda_val];
      sum += val * val;
    }

    float ajj = A[j + j * lda_val] - sum;
    if (ajj <= 0.0f) {
      *info = j + 1;
      return;
    }

    ajj = sqrtf(ajj);
    A[j + j * lda_val] = ajj;

    // Compute column j: A[i,j] = (A[i,j] - sum(A[i,k]*A[j,k] for k<j)) / A[j,j]
    for (int i = j + 1; i < nn; i++) {
      sum = 0.0f;
      for (int k = 0; k < j; k++) {
        sum += A[i + k * lda_val] * A[j + k * lda_val];
      }
      A[i + j * lda_val] = (A[i + j * lda_val] - sum) / ajj;
    }
  }
}

