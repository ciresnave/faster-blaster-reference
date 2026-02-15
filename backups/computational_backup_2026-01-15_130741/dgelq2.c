/* DGELQ2: LQ factorization unblocked (double) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))
#define MIN(a, b) (((a) < (b)) ? (a) : (b))
#define SIGN(a, b) (((b) >= 0) ? fabs(a) : -fabs(a))

LAPACK_KERNEL void dgelq2_(const int *m, const int *n, double *a, const int *lda, double *tau,
             double *work, int *info) {
  int mm = *m;
  int nn = *n;
  int ldaa = *lda;
  int k = MIN(mm, nn);

  *info = 0;

  if (mm < 0) {
    *info = -1;
  } else if (nn < 0) {
    *info = -2;
  } else if (ldaa < MAX(1, mm)) {
    *info = -4;
  }

  if (*info != 0)
    return;

  for (int i = 0; i < k; i++) {
    double alpha = a[i + i * ldaa];
    double norm = 0.0;

    for (int j = i; j < nn; j++) {
      norm += a[i + j * ldaa] * a[i + j * ldaa];
    }
    norm = sqrt(norm);

    if (norm != 0.0) {
      double beta = -SIGN(norm, alpha);
      tau[i] = (beta - alpha) / beta;

      for (int j = i; j < nn; j++) {
        a[i + j * ldaa] /= (alpha - beta);
      }
      a[i + i * ldaa] = beta;

      if (i < mm - 1) {
        for (int k = i + 1; k < mm; k++) {
          double sum = 0.0;
          for (int j = i; j < nn; j++) {
            sum += a[k + j * ldaa] * a[i + j * ldaa];
          }
          sum *= tau[i];
          for (int j = i; j < nn; j++) {
            a[k + j * ldaa] -= sum * a[i + j * ldaa];
          }
        }
      }
    } else {
      tau[i] = 0.0;
    }
  }
}

