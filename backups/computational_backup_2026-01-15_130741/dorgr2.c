/* DORGR2: Generate Q from RQ factorization (double) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))

LAPACK_KERNEL void dorgr2_(const int *m, const int *n, const int *k, double *a,
             const int *lda, const double *tau, double *work, int *info) {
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

  for (int i = 0; i < mm - kk; i++) {
    for (int j = 0; j < nn; j++) {
      a[i + j * ldaa] = 0.0;
    }
    a[i + (nn - mm + i) * ldaa] = 1.0;
  }

  for (int i = 0; i < kk; i++) {
    int row = mm - kk + i;

    if (row > 0) {
      a[row + (nn - mm + row) * ldaa] = 1.0;

      for (int j = 0; j < row; j++) {
        double sum = 0.0;
        for (int l = nn - mm + row; l < nn; l++) {
          sum += a[row + l * ldaa] * a[j + l * ldaa];
        }
        sum *= tau[i];
        for (int l = nn - mm + row; l < nn; l++) {
          a[j + l * ldaa] -= sum * a[row + l * ldaa];
        }
      }
    }

    for (int l = nn - mm + row + 1; l < nn; l++) {
      a[row + l * ldaa] *= -tau[i];
    }
    a[row + (nn - mm + row) * ldaa] = 1.0 - tau[i];

    for (int l = 0; l < nn - mm + row; l++) {
      a[row + l * ldaa] = 0.0;
    }
  }
}

