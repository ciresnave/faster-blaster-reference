/* DORG2L: Generate Q from QL factorization (double) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))

LAPACK_KERNEL void dorg2l_(const int *m, const int *n, const int *k, double *a,
             const int *lda, const double *tau, double *work, int *info) {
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

  for (int j = 0; j < nn - kk; j++) {
    for (int i = 0; i < mm; i++) {
      a[i + j * ldaa] = 0.0;
    }
    a[(mm - nn + j) + j * ldaa] = 1.0;
  }

  for (int i = kk - 1; i >= 0; i--) {
    int col = nn - kk + i;

    if (col < nn - 1) {
      a[(mm - kk + i) + col * ldaa] = 1.0;

      for (int j = col + 1; j < nn; j++) {
        double sum = 0.0;
        for (int l = 0; l <= mm - kk + i; l++) {
          sum += a[l + col * ldaa] * a[l + j * ldaa];
        }
        sum *= tau[i];
        for (int l = 0; l <= mm - kk + i; l++) {
          a[l + j * ldaa] -= sum * a[l + col * ldaa];
        }
      }
    }

    for (int l = 0; l < mm - kk + i; l++) {
      a[l + col * ldaa] *= -tau[i];
    }
    a[(mm - kk + i) + col * ldaa] = 1.0 - tau[i];

    for (int l = mm - kk + i + 1; l < mm; l++) {
      a[l + col * ldaa] = 0.0;
    }
  }
}

