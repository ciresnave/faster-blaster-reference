/* DGEHD2: Hessenberg reduction unblocked (double) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))
#define SIGN(a, b) (((b) >= 0) ? fabs(a) : -fabs(a))

LAPACK_KERNEL void dgehd2_(const int *n, const int *ilo, const int *ihi, double *a,
             const int *lda, double *tau, double *work, int *info) {
  int nn = *n;
  int iloo = *ilo - 1;
  int ihii = *ihi - 1;
  int ldaa = *lda;

  *info = 0;

  if (nn < 0) {
    *info = -1;
  } else if (iloo < 0 || iloo >= nn) {
    *info = -2;
  } else if (ihii < iloo || ihii >= nn) {
    *info = -3;
  } else if (ldaa < MAX(1, nn)) {
    *info = -5;
  }

  if (*info != 0)
    return;

  for (int i = iloo; i < ihii; i++) {
    if (i + 2 <= ihii) {
      double alpha = a[(i + 1) + i * ldaa];
      double norm = 0.0;

      for (int k = i + 1; k <= ihii; k++) {
        norm += a[k + i * ldaa] * a[k + i * ldaa];
      }
      norm = sqrt(norm);

      if (norm != 0.0) {
        double beta = -SIGN(norm, alpha);
        tau[i] = (beta - alpha) / beta;

        for (int k = i + 1; k <= ihii; k++) {
          a[k + i * ldaa] /= (alpha - beta);
        }

        for (int j = i + 1; j < nn; j++) {
          double sum = 0.0;
          for (int k = i + 1; k <= ihii; k++) {
            sum += a[k + i * ldaa] * a[k + j * ldaa];
          }
          sum *= tau[i];
          for (int k = i + 1; k <= ihii; k++) {
            a[k + j * ldaa] -= sum * a[k + i * ldaa];
          }
        }

        for (int j = 0; j <= ihii; j++) {
          double sum = 0.0;
          for (int k = i + 1; k <= ihii; k++) {
            sum += a[j + k * ldaa] * a[k + i * ldaa];
          }
          sum *= tau[i];
          for (int k = i + 1; k <= ihii; k++) {
            a[j + k * ldaa] -= sum * a[k + i * ldaa];
          }
        }

        a[(i + 1) + i * ldaa] = beta;
      } else {
        tau[i] = 0.0;
      }
    } else {
      tau[i] = 0.0;
    }
  }
}

