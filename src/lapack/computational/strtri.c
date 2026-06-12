/**
 * @file strtri.c
 * @brief Reference implementation of STRTRI (Triangular matrix inversion)
 *
 * STRTRI computes the inverse of a triangular matrix A
 */

#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void strtri_(const char *uplo, const char *diag, const int *n, float *A,
             const int *lda, int *info) {

  int nn = *n;
  int lda_val = *lda;
  char uplo_val = *uplo;
  char diag_val = *diag;

  *info = 0;

  if (!(uplo_val == 'U' || uplo_val == 'u' || uplo_val == 'L' || uplo_val == 'l')) {
      *info = -1;
      return;
  }

  if (!(diag_val == 'N' || diag_val == 'n' || diag_val == 'U' || diag_val == 'u')) {
      *info = -2;
      return;
  }

  if (nn < 0) {
      *info = -3;
      return;
  }

  if (lda_val < ((nn > 1) ? nn : 1)) {
      *info = -5;
      return;
  }

  if (nn == 0) {
      return;
  }

  int is_lower = (uplo_val == 'L' || uplo_val == 'l');
  int is_unit = (diag_val == 'U' || diag_val == 'u');

  if (is_lower) {
    /* Invert lower triangular */
    for (int j = 0; j < nn; j++) {
      if (!is_unit) {
        if (A[j + j * lda_val] == 0.0f) {
          *info = j + 1;
          return;
        }
        A[j + j * lda_val] = 1.0f / A[j + j * lda_val];
      }
      /* A[j,j] == 1/T[j,j] now (non-unit) or original 1.0 (unit) */
      for (int i = j + 1; i < nn; i++) {
        float sum = 0.0f;
        for (int k = j; k < i; k++) {
          sum -= A[i + k * lda_val] * A[k + j * lda_val];
        }
        /* Divide by original T[i,i] (not yet processed) */
        A[i + j * lda_val] = is_unit ? sum : sum / A[i + i * lda_val];
      }
    }
  } else {
    /* Invert upper triangular */
    for (int j = nn - 1; j >= 0; j--) {
      if (!is_unit) {
        if (A[j + j * lda_val] == 0.0f) {
          *info = j + 1;
          return;
        }
        A[j + j * lda_val] = 1.0f / A[j + j * lda_val];
      }
      /* A[j,j] == 1/T[j,j] now (non-unit) or original 1.0 (unit) */
      for (int i = j - 1; i >= 0; i--) {
        float sum = 0.0f;
        for (int k = i + 1; k <= j; k++) {
          sum -= A[i + k * lda_val] * A[k + j * lda_val];
        }
        /* Divide by original T[i,i] (not yet processed in this direction) */
        A[i + j * lda_val] = is_unit ? sum : sum / A[i + i * lda_val];
      }
    }
  }
}
