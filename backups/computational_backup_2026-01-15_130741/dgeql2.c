/* DGEQL2: QL factorization unblocked (double) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))
#define MIN(a, b) (((a) < (b)) ? (a) : (b))
#define SIGN(a, b) (((b) >= 0) ? fabs(a) : -fabs(a))

LAPACK_KERNEL void dgeql2_(const int *m, const int *n, double *a, const int *lda, double *tau,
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
    int col = nn - k + i;

    double alpha = a[(mm - k + i) + col * ldaa];
    double norm = 0.0;

    for (int j = 0; j <= mm - k + i; j++) {
      norm += a[j + col * ldaa] * a[j + col * ldaa];
    }
    norm = sqrt(norm);

    if (norm != 0.0) {
      double beta = -SIGN(norm, alpha);
      tau[i] = (beta - alpha) / beta;

      for (int j = 0; j <= mm - k + i; j++) {
        a[j + col * ldaa] /= (alpha - beta);
      }
      a[(mm - k + i) + col * ldaa] = beta;

      for (int j = 0; j < col; j++) {
        double sum = 0.0;
        for (int l = 0; l <= mm - k + i; l++) {
          sum += a[l + col * ldaa] * a[l + j * ldaa];
        }
        sum *= tau[i];
        for (int l = 0; l <= mm - k + i; l++) {
          a[l + j * ldaa] -= sum * a[l + col * ldaa];
        }
      }
    } else {
      tau[i] = 0.0;
    }
  }
}

