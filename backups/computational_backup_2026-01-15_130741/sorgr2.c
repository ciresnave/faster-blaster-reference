/* SORGR2: Generate Q from RQ factorization (single) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))

LAPACK_KERNEL void sorgr2_(const int *m, const int *n, const int *k, float *a, const int *lda,
             const float *tau, float *work, int *info) {
  /* SORGR2: Generate m-by-n matrix Q with orthonormal rows
   * from RQ factorization (Q stored as product of elementary reflectors)
   */

  int mm = *m;
  int nn = *n;
  int kk = *k;
  int ldaa = *lda;

  *info = 0;

  if (mm < 0) {
    *info = -1;
  } else if (nn < mm) {
    *info = -2;
  } else if (kk < 0 || kk > mm) {
    *info = -3;
  } else if (ldaa < MAX(1, mm)) {
    *info = -5;
  }

  if (*info != 0)
    return;
  if (mm == 0)
    return;

  // Initialize rows 0:m-k-1 to rows of identity matrix
  for (int i = 0; i < mm - kk; i++) {
    for (int j = 0; j < nn; j++) {
      a[i + j * ldaa] = 0.0f;
    }
    a[i + (nn - mm + i) * ldaa] = 1.0f;
  }

  // Apply H(i) from right, processing from top to bottom
  for (int i = 0; i < kk; i++) {
    int row = mm - kk + i;

    if (row > 0) {
      // Apply H(i) to A(0:row, nn-m+row:n-1)
      a[row + (nn - mm + row) * ldaa] = 1.0f;

      for (int j = 0; j < row; j++) {
        float sum = 0.0f;
        for (int l = nn - mm + row; l < nn; l++) {
          sum += a[row + l * ldaa] * a[j + l * ldaa];
        }
        sum *= tau[i];
        for (int l = nn - mm + row; l < nn; l++) {
          a[j + l * ldaa] -= sum * a[row + l * ldaa];
        }
      }
    }

    // Scale row by -tau
    for (int l = nn - mm + row + 1; l < nn; l++) {
      a[row + l * ldaa] *= -tau[i];
    }
    a[row + (nn - mm + row) * ldaa] = 1.0f - tau[i];

    // Set columns before diagonal to zero
    for (int l = 0; l < nn - mm + row; l++) {
      a[row + l * ldaa] = 0.0f;
    }
  }
}

