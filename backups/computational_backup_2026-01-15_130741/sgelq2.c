/* SGELQ2: LQ factorization unblocked (single) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))
#define MIN(a, b) (((a) < (b)) ? (a) : (b))
#define SIGN(a, b) (((b) >= 0) ? fabsf(a) : -fabsf(a))

LAPACK_KERNEL void sgelq2_(const int *m, const int *n, float *a, const int *lda, float *tau,
             float *work, int *info) {
  /* SGELQ2: Compute LQ factorization A = L*Q
   * where L is lower trapezoidal and Q is orthogonal
   */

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
    // Generate elementary reflector H(i) to annihilate A(i,i+1:n)
    float alpha = a[i + i * ldaa];
    float norm = 0.0f;

    for (int j = i; j < nn; j++) {
      norm += a[i + j * ldaa] * a[i + j * ldaa];
    }
    norm = sqrtf(norm);

    if (norm != 0.0f) {
      float beta = -SIGN(norm, alpha);
      tau[i] = (beta - alpha) / beta;

      for (int j = i; j < nn; j++) {
        a[i + j * ldaa] /= (alpha - beta);
      }
      a[i + i * ldaa] = beta;

      // Apply H(i) to A(i+1:m,i:n) from the right
      if (i < mm - 1) {
        for (int k = i + 1; k < mm; k++) {
          float sum = 0.0f;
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
      tau[i] = 0.0f;
    }
  }
}

