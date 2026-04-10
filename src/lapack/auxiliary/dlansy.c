#include "../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <ctype.h>

/**
 * DLANSY - Compute norm of a symmetric matrix (double precision)
 *
 * Returns the value of the norm specified by NORM:
 *   'M' or 'm': max(abs(A(i,j)))
 *   '1' or 'O' or 'o': one norm (max column sum)
 *   'I' or 'i': infinity norm (max row sum)
 *   'F' or 'f' or 'E' or 'e': Frobenius norm
 *
 * For symmetric matrices, the one norm equals the infinity norm.
 */
LAPACK_AUX FBR_EXPORT double dlansy_(const char *norm, const char *uplo, const int *n,
               const double *A, const int *lda, double *work) {
  int i, j;
  double result = 0.0;
  double value, scale, sum;
  char ntype = (char)toupper((unsigned char)norm[0]);
  char ul = (char)toupper((unsigned char)uplo[0]);

  if (*n == 0)
    return 0.0;

  if (ntype == 'M') {
      if (ul == 'U') {
          for (j = 0; j < *n; j++)
              for (i = 0; i <= j; i++) {
                  value = fabs(A[i + j * *lda]);
                  if (value > result)
                      result = value;
              }
      } else {
          for (j = 0; j < *n; j++)
              for (i = j; i < *n; i++) {
                  value = fabs(A[i + j * *lda]);
                  if (value > result)
                      result = value;
              }
      }
  } else if (ntype == 'I' || ntype == '1' || ntype == 'O') {
      for (i = 0; i < *n; i++)
          work[i] = 0.0;

      if (ul == 'U') {
          for (j = 0; j < *n; j++) {
              sum = 0.0;
              for (i = 0; i < j; i++) {
                  value = fabs(A[i + j * *lda]);
                  sum += value;
                  work[i] += value;
              }
              work[j] = sum + fabs(A[j + j * *lda]);
          }
      } else {
          for (j = 0; j < *n; j++) {
              sum = 0.0;
              for (i = j + 1; i < *n; i++) {
                  value = fabs(A[i + j * *lda]);
                  sum += value;
                  work[i] += value;
              }
              work[j] += sum + fabs(A[j + j * *lda]);
          }
      }
      for (i = 0; i < *n; i++)
          if (work[i] > result)
              result = work[i];
  } else if (ntype == 'F' || ntype == 'E') {
      scale = 0.0;
      sum = 1.0;

      if (ul == 'U') {
          for (j = 1; j < *n; j++) {
              for (i = 0; i < j; i++) {
                  value = fabs(A[i + j * *lda]);
                  if (value != 0.0) {
                      if (value > scale) {
                          sum = 1.0 + sum * (scale / value) * (scale / value);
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
                  value = fabs(A[i + j * *lda]);
                  if (value != 0.0) {
                      if (value > scale) {
                          sum = 1.0 + sum * (scale / value) * (scale / value);
                          scale = value;
                      } else {
                          sum += (value / scale) * (value / scale);
                      }
                  }
              }
          }
      }
      sum *= 2.0;
      for (i = 0; i < *n; i++) {
          value = fabs(A[i + i * *lda]);
          if (value != 0.0) {
              if (value > scale) {
                  sum = 1.0 + sum * (scale / value) * (scale / value);
                  scale = value;
              } else {
                  sum += (value / scale) * (value / scale);
              }
          }
      }
      result = scale * sqrt(sum);
  }

  return result;
}
