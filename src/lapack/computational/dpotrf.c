#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void dpotrf_(char *uplo, int *n, double *A, int *lda,
             int *info) {
    if (!n || !lda || !info) {
        if (info) {
            *info = 0;
        }
        return;
    }

  int i, j, k;
  double ajj, inv_diag, aij;

  *info = 0;
  if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
      *info = -1;
      return;
  }
  if (*n < 0) {
      *info = -2;
      return;
  }
  if (*lda < ((*n > 1) ? *n : 1)) {
      *info = -4;
      return;
  }
  if (*n == 0 || !A)
      return;

  int is_lower = (*uplo == 'L' || *uplo == 'l');

  if (is_lower) {
    /* Cholesky factorization of lower triangular */
    for (j = 0; j < *n; j++) {
      ajj = A[j + j * *lda];

      /* Compute L(j,j) = sqrt(A(j,j) - sum_{k=0}^{j-1} L(j,k)^2) */
      for (k = 0; k < j; k++) {
        ajj -= A[j + k * *lda] * A[j + k * *lda];
      }

      if (ajj <= 0.0) {
        *info = j + 1;
        return;
      }

      A[j + j * *lda] = sqrt(ajj);

      /* Update column j+1:n */
      if (j < *n - 1) {
        inv_diag = 1.0 / A[j + j * *lda];
        for (i = j + 1; i < *n; i++) {
          aij = A[i + j * *lda];
          for (k = 0; k < j; k++) {
            aij -= A[i + k * *lda] * A[j + k * *lda];
          }
          A[i + j * *lda] = aij * inv_diag;
        }
      }
    }
  } else {
    /* Cholesky factorization of upper triangular */
    for (j = 0; j < *n; j++) {
      ajj = A[j + j * *lda];

      /* Compute U(j,j) = sqrt(A(j,j) - sum_{k=0}^{j-1} U(k,j)^2) */
      for (k = 0; k < j; k++) {
        ajj -= A[k + j * *lda] * A[k + j * *lda];
      }

      if (ajj <= 0.0) {
        *info = j + 1;
        return;
      }

      A[j + j * *lda] = sqrt(ajj);

      /* Update row j, columns j+1:n */
      if (j < *n - 1) {
        inv_diag = 1.0 / A[j + j * *lda];
        for (i = j + 1; i < *n; i++) {
          aij = A[j + i * *lda];
          for (k = 0; k < j; k++) {
            aij -= A[k + j * *lda] * A[k + i * *lda];
          }
          A[j + i * *lda] = aij * inv_diag;
        }
      }
    }
  }
}
