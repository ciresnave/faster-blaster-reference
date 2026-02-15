/* SORGL2: Generate Q from LQ factorization (single) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))

LAPACK_KERNEL void sorgl2_(const int *m, const int *n, const int *k, float *a, const int *lda,
             const float *tau, float *work, int *info) {
  /* SORGL2: Generate m-by-n matrix Q with orthonormal rows
   * from LQ factorization (Q stored as product of elementary reflectors)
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

  // Initialize rows k:m-1 to rows of identity matrix
  for (int i = kk; i < mm; i++) {
    for (int j = 0; j < nn; j++) {
      a[i + j * ldaa] = 0.0f;
    }
    a[i + i * ldaa] = 1.0f;
  }

  // Apply H(i) from right, processing from bottom to top
  for (int i = kk - 1; i >= 0; i--) {
    if (i < nn - 1) {
      // Apply H(i) to A(i:m-1, i+1:n-1)
      a[i + i * ldaa] = 1.0f;

      for (int j = i; j < mm; j++) {
        float sum = 0.0f;
        for (int l = i; l < nn; l++) {
          sum += a[i + l * ldaa] * a[j + l * ldaa];
        }
        sum *= tau[i];
        for (int l = i; l < nn; l++) {
          a[j + l * ldaa] -= sum * a[i + l * ldaa];
        }
      }
    }

    // Scale row by -tau
    for (int l = i + 1; l < nn; l++) {
      a[i + l * ldaa] *= -tau[i];
    }
    a[i + i * ldaa] = 1.0f - tau[i];

    // Set columns before diagonal to zero
    for (int l = 0; l < i; l++) {
      a[i + l * ldaa] = 0.0f;
    }
  }
}

