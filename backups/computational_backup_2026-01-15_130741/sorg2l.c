/* SORG2L: Generate Q from QL factorization (single) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))

LAPACK_KERNEL void sorg2l_(const int *m, const int *n, const int *k, float *a, const int *lda,
             const float *tau, float *work, int *info) {
  /* SORG2L: Generate m-by-n matrix Q with orthonormal columns
   * from QL factorization (Q stored as product of elementary reflectors)
   */

  int mm = *m;
  int nn = *n;
  int kk = *k;
  int ldaa = *lda;

  *info = 0;

  if (mm < 0) {
    *info = -1;
  } else if (nn < 0 || nn > mm) {
    *info = -2;
  } else if (kk < 0 || kk > nn) {
    *info = -3;
  } else if (ldaa < MAX(1, mm)) {
    *info = -5;
  }

  if (*info != 0)
    return;
  if (nn == 0)
    return;

  // Initialize columns k+1:n to columns of identity matrix
  for (int j = 0; j < nn - kk; j++) {
    for (int i = 0; i < mm; i++) {
      a[i + j * ldaa] = 0.0f;
    }
    a[(mm - nn + j) + j * ldaa] = 1.0f;
  }

  // Apply H(i) from left, processing reflectors from right to left
  for (int i = kk - 1; i >= 0; i--) {
    int col = nn - kk + i;

    if (col < nn - 1) {
      // Apply H(i) to A(0:m-k+i, col+1:n-1)
      a[(mm - kk + i) + col * ldaa] = 1.0f;

      for (int j = col + 1; j < nn; j++) {
        float sum = 0.0f;
        for (int l = 0; l <= mm - kk + i; l++) {
          sum += a[l + col * ldaa] * a[l + j * ldaa];
        }
        sum *= tau[i];
        for (int l = 0; l <= mm - kk + i; l++) {
          a[l + j * ldaa] -= sum * a[l + col * ldaa];
        }
      }
    }

    // Scale column by -tau
    for (int l = 0; l < mm - kk + i; l++) {
      a[l + col * ldaa] *= -tau[i];
    }
    a[(mm - kk + i) + col * ldaa] = 1.0f - tau[i];

    // Set rows below diagonal to zero
    for (int l = mm - kk + i + 1; l < mm; l++) {
      a[l + col * ldaa] = 0.0f;
    }
  }
}

