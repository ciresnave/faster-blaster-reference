#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void spotrs_(const char *uplo, const int *n, const int *nrhs, const float *A,
             const int *lda, float *B, const int *ldb, int *info) {
  int i, j, k;
  float sum;
  int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');

  *info = 0;
  if (*n <= 0 || *nrhs <= 0)
    return;

  if (is_lower) {
    /* Solve L*Y = B (forward substitution) */
    for (j = 0; j < *nrhs; j++) {
      float *b = &B[j * *ldb];

      for (i = 0; i < *n; i++) {
        sum = b[i];
        for (k = 0; k < i; k++) {
          sum -= A[i + k * *lda] * b[k];
        }
        b[i] = sum / A[i + i * *lda];
      }
    }

    /* Solve L^T*X = Y (backward substitution) */
    for (j = 0; j < *nrhs; j++) {
      float *b = &B[j * *ldb];

      for (i = *n - 1; i >= 0; i--) {
        sum = b[i];
        for (k = i + 1; k < *n; k++) {
          sum -= A[k + i * *lda] * b[k];
        }
        b[i] = sum / A[i + i * *lda];
      }
    }
  } else {
      /* A = U^T * U — solve in two steps:
       * Step 1: Solve U^T * Y = B (forward substitution over U^T)
       * Step 2: Solve U   * X = Y (backward substitution over U)
       */

      /* Step 1: Solve U^T * Y = B using forward substitution.
       * U^T[i,k] = U[k,i] = A[k + i*lda] for k < i */
      for (j = 0; j < *nrhs; j++) {
          float *b = &B[j * *ldb];

          for (i = 0; i < *n; i++) {
              sum = b[i];
              for (k = 0; k < i; k++) {
                  sum -= A[k + i * *lda] * b[k];
              }
              b[i] = sum / A[i + i * *lda];
          }
    }

    /* Step 2: Solve U * X = Y using backward substitution.
     * U[i,k] = A[i + k*lda] for k > i */
    for (j = 0; j < *nrhs; j++) {
      float *b = &B[j * *ldb];

      for (i = *n - 1; i >= 0; i--) {
          sum = b[i];
          for (k = i + 1; k < *n; k++) {
              sum -= A[i + k * *lda] * b[k];
          }
          b[i] = sum / A[i + i * *lda];
      }
    }
  }
}

/* spotrs: no-underscore C alias for Fortran-convention spotrs_ */
FBR_EXPORT void spotrs(const char *uplo, const int *n, const int *nrhs, const float *A,
             const int *lda, float *B, const int *ldb, int *info) {
    spotrs_(uplo, n, nrhs, A, lda, B, ldb, info);
}
