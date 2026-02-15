/* sgeqr2 - QR factorization (level 2, single precision)
 * Computes QR factorization of m-by-n matrix A = Q * R
 * R is stored in upper triangle, Householder reflectors in columns */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL void sgeqr2_(const int *m, const int *n, float *A, const int *lda, float *work,
             const int *lwork, int *info) {
  int mm = *m;
  int nn = *n;
  int lda_val = *lda;

  *info = 0;
  if (mm <= 0 || nn <= 0)
    return;

  int k_max = (mm < nn) ? mm : nn;

  // QR factorization using Householder reflections
  for (int k = 0; k < k_max; k++) {
    // Compute norm of column k below diagonal
    float norm = 0.0f;
    for (int i = k; i < mm; i++) {
      float val = A[i + k * lda_val];
      norm += val * val;
    }
    norm = sqrtf(norm);

    if (norm < 1e-7f)
      continue;

    // Compute Householder reflection
    float akk = A[k + k * lda_val];
    float alpha = (akk >= 0) ? -norm : norm;
    float tau = (alpha - akk) / alpha;

    // Scale column k
    for (int i = k; i < mm; i++) {
      A[i + k * lda_val] /= (akk - alpha);
    }
    A[k + k * lda_val] = alpha;

    // Apply reflection to remaining columns
    for (int j = k + 1; j < nn; j++) {
      float dot = 0.0f;
      for (int i = k; i < mm; i++) {
        dot += A[i + k * lda_val] * A[i + j * lda_val];
      }
      dot *= tau;

      for (int i = k; i < mm; i++) {
        A[i + j * lda_val] -= dot * A[i + k * lda_val];
      }
    }

    // Store tau in work array if provided
    if (work && k < *lwork) {
      work[k] = tau;
    }
  }
}

