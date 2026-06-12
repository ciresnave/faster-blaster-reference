#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void dpotrs_(const char *uplo, const int *n, const int *nrhs, const double *A,
             const int *lda, double *B, const int *ldb, int *info) {
    if (!n || !nrhs || !lda || !ldb || !info) {
        if (info) {
            *info = 0;
        }
        return;
    }

  int i, j, k;
  double sum;
  int n_val = *n;
  int nrhs_val = *nrhs;
  int lda_val = *lda;
  int ldb_val = *ldb;

  *info = 0;
  if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
      *info = -1;
      return;
  }
  if (n_val < 0) {
      *info = -2;
      return;
  }
  if (nrhs_val < 0) {
      *info = -3;
      return;
  }
  if (lda_val < ((n_val > 1) ? n_val : 1)) {
      *info = -5;
      return;
  }
  if (ldb_val < ((n_val > 1) ? n_val : 1)) {
      *info = -7;
      return;
  }
  if (n_val == 0 || nrhs_val == 0 || !A || !B)
      return;

  int is_lower = (*uplo == 'L' || *uplo == 'l');

  if (is_lower) {
    /* Solve L*Y = B (forward substitution) */
    for (j = 0; j < nrhs_val; j++) {
        double *b = &B[j * ldb_val];

        for (i = 0; i < n_val; i++) {
            sum = b[i];
            for (k = 0; k < i; k++) {
                sum -= A[i + k * lda_val] * b[k];
            }
            b[i] = sum / A[i + i * lda_val];
        }
    }

    /* Solve L^T*X = Y (backward substitution) */
    for (j = 0; j < nrhs_val; j++) {
        double *b = &B[j * ldb_val];

        for (i = n_val - 1; i >= 0; i--) {
            sum = b[i];
            for (k = i + 1; k < n_val; k++) {
                sum -= A[k + i * lda_val] * b[k];
            }
            b[i] = sum / A[i + i * lda_val];
        }
    }
  } else {
      /* A = U^T * U — solve in two steps:
       * Step 1: Solve U^T * Y = B (forward substitution over U^T = lower part of col-major U)
       * Step 2: Solve U   * X = Y (backward substitution over upper triangular U)
       */

      /* Step 1: Solve U^T * Y = B using forward substitution.
       * U^T[i,k] = U[k,i] = A[k + i*lda] for k < i  (upper triangle of A, column i)  */
      for (j = 0; j < nrhs_val; j++) {
          double *b = &B[j * ldb_val];

          for (i = 0; i < n_val; i++) {
              sum = b[i];
              for (k = 0; k < i; k++) {
                  sum -= A[k + i * lda_val] * b[k];
              }
              b[i] = sum / A[i + i * lda_val];
          }
      }

    /* Step 2: Solve U * X = Y using backward substitution.
     * U[i,k] = A[i + k*lda] for k > i  (upper triangle of A, row i) */
      for (j = 0; j < nrhs_val; j++) {
          double *b = &B[j * ldb_val];

          for (i = n_val - 1; i >= 0; i--) {
              sum = b[i];
              for (k = i + 1; k < n_val; k++) {
                  sum -= A[i + k * lda_val] * b[k];
              }
              b[i] = sum / A[i + i * lda_val];
          }
      }
  }
}
