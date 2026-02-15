/* dgetf2 - LU factorization without pivoting (level 2)
 * Computes LU factorization of m-by-n matrix A = L * U */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL void dgetf2_(const int *m, const int *n, double *A, const int *lda,
             double *work, const int *lwork, int *info) {
  int mm = *m;
  int nn = *n;
  int lda_val = *lda;

  *info = 0;
  if (mm <= 0 || nn <= 0)
    return;

  int min_dim = (mm < nn) ? mm : nn;

  // LU factorization without pivoting
  for (int k = 0; k < min_dim; k++) {
    // Check for zero pivot
    if (fabs(A[k + k * lda_val]) < 1e-14) {
      *info = k + 1;
      return;
    }

    // Compute multipliers for column k
    double pivot = A[k + k * lda_val];
    for (int i = k + 1; i < mm; i++) {
      A[i + k * lda_val] /= pivot;
    }

    // Update trailing submatrix
    for (int j = k + 1; j < nn; j++) {
      double ajk = A[k + j * lda_val];
      for (int i = k + 1; i < mm; i++) {
        A[i + j * lda_val] -= A[i + k * lda_val] * ajk;
      }
    }
  }
}

