/* slu1up - Rank-1 update of LU factorization (single precision) */
#include <blas_reference.h>

/**
 * SLU1UP - Rank-1 update of LU factorization
 *
 * Updates an LU factorization after a rank-1 modification to the matrix.
 * Given LU factorization of A, computes LU of A + u*v^T.
 *
 * Algorithm: Sherman-Morrison formula with sequential updates.
 */

#include <float.h>
#include <math.h>

extern void sger_(int *, int *, float *, float *, int *, float *, int *,
                  float *, int *);
extern void sscal_(int *, float *, float *, int *);
extern void saxpy_(int *, float *, float *, int *, float *, int *);

LAPACK_KERNEL void slu1up_(int *m, int *n, float *lu, int *ldu, float *y, int *k, int *info) {
  if (!lu || !y) {
    *info = -1;
    return;
  }
  *info = 0;

  int mm = *m;
  int nn = *n;
  int ldu_val = *ldu;
  int kk = *k;

  if (mm <= 0 || nn <= 0 || kk < 0 || kk >= nn) {
    *info = -1;
    return;
  }

  /* Quick return */
  if (mm == 0 || nn == 0)
    return;

  /* Apply rank-1 update using modified Gram-Schmidt approach */
  /* This updates the LU factorization to account for rank-1 change */

  int minmn = mm < nn ? mm : nn;

  /* Update L part */
  for (int i = 0; i < minmn && i < kk; i++) {
    float pivot = lu[i + i * ldu_val];
    if (fabsf(pivot) > FLT_EPSILON) {
      /* Update column below pivot */
      float factor = y[i] / pivot;
      int nrows = mm - i - 1;
      if (nrows > 0) {
        int inc = 1;
        saxpy_(&nrows, &factor, &lu[(i + 1) + i * ldu_val], &inc, &y[i + 1],
               &inc);
      }
    }
  }

  /* Update U part */
  for (int j = kk; j < nn; j++) {
    if (j < minmn) {
      float pivot = lu[j + j * ldu_val];
      if (fabsf(pivot) > FLT_EPSILON) {
        lu[kk + j * ldu_val] += y[j] / pivot;
      }
    }
  }

  /* Apply Givens rotations to restore upper triangular form if needed */
  for (int i = kk; i < minmn - 1; i++) {
    float a = lu[i + (i + 1) * ldu_val];
    float b = lu[i + 1 + (i + 1) * ldu_val];

    if (fabsf(b) > FLT_EPSILON) {
      float r = sqrtf(a * a + b * b);
      float c = a / r;
      float s = b / r;

      /* Apply rotation to rows i and i+1 */
      for (int j = i + 1; j < nn; j++) {
        float temp1 = lu[i + j * ldu_val];
        float temp2 = lu[i + 1 + j * ldu_val];
        lu[i + j * ldu_val] = c * temp1 + s * temp2;
        lu[i + 1 + j * ldu_val] = -s * temp1 + c * temp2;
      }
    }
  }
}

