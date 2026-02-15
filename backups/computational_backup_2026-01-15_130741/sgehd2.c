/* SGEHD2: Hessenberg reduction unblocked (single) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))
#define SIGN(a, b) (((b) >= 0) ? fabsf(a) : -fabsf(a))

LAPACK_KERNEL void sgehd2_(const int *n, const int *ilo, const int *ihi, float *a,
             const int *lda, float *tau, float *work, int *info) {
  /* SGEHD2: Reduce to upper Hessenberg form A = Q*H*Q^T
   * Unblocked algorithm using Householder reflections
   */

  int nn = *n;
  int iloo = *ilo - 1; // Convert to 0-based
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
    // Generate elementary reflector H(i) to annihilate A(i+2:ihi,i)
    if (i + 2 <= ihii) {
      float alpha = a[(i + 1) + i * ldaa];
      float norm = 0.0f;

      for (int k = i + 1; k <= ihii; k++) {
        norm += a[k + i * ldaa] * a[k + i * ldaa];
      }
      norm = sqrtf(norm);

      if (norm != 0.0f) {
        float beta = -SIGN(norm, alpha);
        tau[i] = (beta - alpha) / beta;

        for (int k = i + 1; k <= ihii; k++) {
          a[k + i * ldaa] /= (alpha - beta);
        }

        // Apply transformation to A(i+1:ihi,i+1:n)
        for (int j = i + 1; j < nn; j++) {
          float sum = 0.0f;
          for (int k = i + 1; k <= ihii; k++) {
            sum += a[k + i * ldaa] * a[k + j * ldaa];
          }
          sum *= tau[i];
          for (int k = i + 1; k <= ihii; k++) {
            a[k + j * ldaa] -= sum * a[k + i * ldaa];
          }
        }

        // Apply transformation to A(0:ihi,i+1:ihi)
        for (int j = 0; j <= ihii; j++) {
          float sum = 0.0f;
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
        tau[i] = 0.0f;
      }
    } else {
      tau[i] = 0.0f;
    }
  }
}

