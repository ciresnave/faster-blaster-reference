/* DGERQ2: RQ factorization unblocked (double) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))
#define MIN(a, b) (((a) < (b)) ? (a) : (b))
#define SIGN(a, b) (((b) >= 0) ? fabs(a) : -fabs(a))

LAPACK_KERNEL void dgerq2_(const int *m, const int *n, double *a, const int *lda, double *tau,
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

  for (int i = k - 1; i >= 0; i--) {
    int row = mm - k + i;

    double alpha = a[row + (nn - k + i) * ldaa];
    double norm = 0.0;

    for (int j = nn - k + i; j < nn; j++) {
      norm += a[row + j * ldaa] * a[row + j * ldaa];
    }
    norm = sqrt(norm);

    if (norm != 0.0) {
      double beta = -SIGN(norm, alpha);
      tau[i] = (beta - alpha) / beta;

      for (int j = nn - k + i; j < nn; j++) {
        a[row + j * ldaa] /= (alpha - beta);
      }
      a[row + (nn - k + i) * ldaa] = beta;

      for (int j = 0; j < row; j++) {
        double sum = 0.0;
        for (int l = nn - k + i; l < nn; l++) {
          sum += a[j + l * ldaa] * a[row + l * ldaa];
        }
        sum *= tau[i];
        for (int l = nn - k + i; l < nn; l++) {
          a[j + l * ldaa] -= sum * a[row + l * ldaa];
        }
      }
    } else {
      tau[i] = 0.0;
    }
  }
}

