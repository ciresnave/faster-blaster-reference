/* DGEBD2: Bidiagonal reduction unblocked (double) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))
#define MIN(a, b) (((a) < (b)) ? (a) : (b))
#define SIGN(a, b) (((b) >= 0) ? fabs(a) : -fabs(a))

LAPACK_KERNEL void dgebd2_(const int *m, const int *n, double *a, const int *lda, double *d,
             double *e, double *tauq, double *taup, double *work, int *info) {
  int mm = *m;
  int nn = *n;
  int ldaa = *lda;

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

  for (int i = 0; i < MIN(mm, nn); i++) {
    double alpha = a[i + i * ldaa];
    double norm = 0.0;
    for (int k = i; k < mm; k++) {
      norm += a[k + i * ldaa] * a[k + i * ldaa];
    }
    norm = sqrt(norm);

    if (norm != 0.0) {
      double beta = -SIGN(norm, alpha);
      tauq[i] = (beta - alpha) / beta;

      for (int k = i; k < mm; k++) {
        a[k + i * ldaa] /= (alpha - beta);
      }
      a[i + i * ldaa] = beta;
    } else {
      tauq[i] = 0.0;
    }
    d[i] = a[i + i * ldaa];

    if (i < nn - 1) {
      for (int j = i + 1; j < nn; j++) {
        double sum = 0.0;
        for (int k = i; k < mm; k++) {
          sum += a[k + i * ldaa] * a[k + j * ldaa];
        }
        sum *= tauq[i];
        for (int k = i; k < mm; k++) {
          a[k + j * ldaa] -= sum * a[k + i * ldaa];
        }
      }

      alpha = a[i + (i + 1) * ldaa];
      norm = 0.0;
      for (int k = i + 1; k < nn; k++) {
        norm += a[i + k * ldaa] * a[i + k * ldaa];
      }
      norm = sqrt(norm);

      if (norm != 0.0) {
        double beta = -SIGN(norm, alpha);
        taup[i] = (beta - alpha) / beta;

        for (int k = i + 1; k < nn; k++) {
          a[i + k * ldaa] /= (alpha - beta);
        }
        a[i + (i + 1) * ldaa] = beta;
      } else {
        taup[i] = 0.0;
      }
      e[i] = a[i + (i + 1) * ldaa];

      for (int k = i + 1; k < mm; k++) {
        double sum = 0.0;
        for (int j = i + 1; j < nn; j++) {
          sum += a[i + j * ldaa] * a[k + j * ldaa];
        }
        sum *= taup[i];
        for (int j = i + 1; j < nn; j++) {
          a[k + j * ldaa] -= sum * a[i + j * ldaa];
        }
      }
    } else {
      taup[i] = 0.0;
      e[i] = 0.0;
    }
  }
}

