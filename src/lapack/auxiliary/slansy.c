#include "../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <ctype.h>

/**
 * SLANSY - Compute norm of a symmetric matrix (single precision)
 *
 * Returns the value of the norm specified by NORM:
 *   'M' or 'm': max(abs(A(i,j)))
 *   '1' or 'O' or 'o': one norm (max column sum)
 *   'I' or 'i': infinity norm (max row sum)
 *   'F' or 'f' or 'E' or 'e': Frobenius norm
 *
 * For symmetric matrices, the one norm equals the infinity norm.
 *
 * Parameters:
 *   norm - type of norm to compute
 *   uplo - 'U': upper triangle stored, 'L': lower triangle stored
 *   n    - order of matrix A
 *   A    - symmetric matrix (only triangle specified by uplo is referenced)
 *   lda  - leading dimension of A
 *   work - workspace of length n (used for 1-norm/inf-norm)
 */
LAPACK_AUX FBR_EXPORT float slansy_(const char *norm, const char *uplo, const int *n, const float *A,
              const int *lda, float *work) {
  int i, j;
  float result = 0.0f;
  float value, scale, sum;
  char ntype = (char)toupper((unsigned char)norm[0]);
  char ul = (char)toupper((unsigned char)uplo[0]);

  if (*n == 0)
    return 0.0f;

  if (ntype == 'M') {
      /* Max norm: max |A(i,j)| over stored triangle */
      if (ul == 'U') {
          for (j = 0; j < *n; j++)
              for (i = 0; i <= j; i++) {
                  value = fabsf(A[i + j * *lda]);
                  if (value > result)
                      result = value;
              }
      } else {
          for (j = 0; j < *n; j++)
              for (i = j; i < *n; i++) {
                  value = fabsf(A[i + j * *lda]);
                  if (value > result)
                      result = value;
              }
      }
  } else if (ntype == 'I' || ntype == '1' || ntype == 'O') {
      /* 1-norm / infinity norm (equal for symmetric matrices) */
      /* Use work array to accumulate column sums efficiently */
      for (i = 0; i < *n; i++)
          work[i] = 0.0f;

      if (ul == 'U') {
          for (j = 0; j < *n; j++) {
              sum = 0.0f;
              for (i = 0; i < j; i++) {
                  value = fabsf(A[i + j * *lda]);
                  sum += value;
                  work[i] += value;
              }
              work[j] = sum + fabsf(A[j + j * *lda]);
          }
      } else {
          for (j = 0; j < *n; j++) {
              sum = 0.0f;
              for (i = j + 1; i < *n; i++) {
                  value = fabsf(A[i + j * *lda]);
                  sum += value;
                  work[i] += value;
              }
              work[j] += sum + fabsf(A[j + j * *lda]);
          }
      }
      for (i = 0; i < *n; i++)
          if (work[i] > result)
              result = work[i];
  } else if (ntype == 'F' || ntype == 'E') {
      /* Frobenius norm: sqrt(sum |A(i,j)|^2) over full symmetric matrix */
      /* Process off-diagonal first, then double, then add diagonal */
      scale = 0.0f;
      sum = 1.0f;

      if (ul == 'U') {
          for (j = 1; j < *n; j++) {
              for (i = 0; i < j; i++) {
                  value = fabsf(A[i + j * *lda]);
                  if (value != 0.0f) {
                      if (value > scale) {
                          sum = 1.0f + sum * (scale / value) * (scale / value);
                          scale = value;
                      } else {
                          sum += (value / scale) * (value / scale);
                      }
                  }
              }
          }
      } else {
          for (j = 0; j < *n - 1; j++) {
              for (i = j + 1; i < *n; i++) {
                  value = fabsf(A[i + j * *lda]);
                  if (value != 0.0f) {
                      if (value > scale) {
                          sum = 1.0f + sum * (scale / value) * (scale / value);
                          scale = value;
                      } else {
                          sum += (value / scale) * (value / scale);
                      }
                  }
              }
          }
      }
      /* Double off-diagonal contribution (symmetric: each appears in both triangles) */
      sum *= 2.0f;
      /* Add diagonal elements */
      for (i = 0; i < *n; i++) {
          value = fabsf(A[i + i * *lda]);
          if (value != 0.0f) {
              if (value > scale) {
                  sum = 1.0f + sum * (scale / value) * (scale / value);
                  scale = value;
              } else {
                  sum += (value / scale) * (value / scale);
              }
          }
      }
      result = scale * sqrtf(sum);
  }

  return result;
}
