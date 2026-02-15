/* DORGL2: Generate Q from LQ factorization (double) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))

LAPACK_KERNEL void dorgl2_(const int *m, const int *n, const int *k, double *a,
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

  for (int i = kk; i < mm; i++) {
    for (int j = 0; j < nn; j++) {
      a[i + j * ldaa] = 0.0;
    }
    a[i + i * ldaa] = 1.0;
  }

  for (int i = kk - 1; i >= 0; i--) {
    if (i < nn - 1) {
      a[i + i * ldaa] = 1.0;

      for (int j = i; j < mm; j++) {
        double sum = 0.0;
        for (int l = i; l < nn; l++) {
          sum += a[i + l * ldaa] * a[j + l * ldaa];
        }
        sum *= tau[i];
        for (int l = i; l < nn; l++) {
          a[j + l * ldaa] -= sum * a[i + l * ldaa];
        }
      }
    }

    for (int l = i + 1; l < nn; l++) {
      a[i + l * ldaa] *= -tau[i];
    }
    a[i + i * ldaa] = 1.0 - tau[i];

    for (int l = 0; l < i; l++) {
      a[i + l * ldaa] = 0.0;
    }
  }
}

