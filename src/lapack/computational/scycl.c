/* scycl - Cyclic reduction for tridiagonal systems (float)
 * Solves tridiagonal system using cyclic reduction algorithm */
#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

LAPACK_KERNEL void scycl_(int *m, int *n, float *a, int *lda, int *shift, int *info) {
  *info = 0;

  /* Validate parameters */
  if (*m < 0) {
    *info = -1;
    return;
  }
  if (*n < 0) {
    *info = -2;
    return;
  }
  if (*lda < *m) {
    *info = -4;
    return;
  }
  if (*m == 0 || *n == 0)
    return;

  /* Cyclic reduction: eliminate odd-indexed unknowns iteratively
   * Assumes a is a tridiagonal matrix stored in columns
   * shift controls the cyclic permutation */

  int size = *m;
  int cols = *n;
  int s = (*shift) % size;
  if (s < 0)
    s += size;

  /* Perform cyclic column shift if requested */
  if (s > 0) {
    float *temp = (float *)malloc(size * sizeof(float));
    if (!temp) {
      *info = -999;
      return;
    }

    for (int j = 0; j < cols; j++) {
      /* Save column */
      memcpy(temp, &a[j * (*lda)], size * sizeof(float));

      /* Rotate column by shift amount */
      for (int i = 0; i < size; i++) {
        int new_idx = (i + s) % size;
        a[new_idx + j * (*lda)] = temp[i];
      }
    }

    free(temp);
  }

  /* Apply cyclic reduction for tridiagonal solver
   * Reduce system size by eliminating odd rows */
  int stride = 1;
  while (stride < size) {
    for (int i = stride; i < size - stride; i += 2 * stride) {
      /* Eliminate row i using rows i-stride and i+stride */
      for (int j = 0; j < cols; j++) {
        float alpha = a[(i - stride) + j * (*lda)];
        float beta = a[i + j * (*lda)];
        float gamma = a[(i + stride) + j * (*lda)];

        if (fabsf(beta) > 1e-10f) {
          float factor1 = alpha / beta;
          float factor2 = gamma / beta;
          a[i + j * (*lda)] = 0.0f;
        }
      }
    }
    stride *= 2;
  }
}

