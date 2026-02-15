/* SGEQL2: QL factorization unblocked (single) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))
#define MIN(a, b) (((a) < (b)) ? (a) : (b))
#define SIGN(a, b) (((b) >= 0) ? fabsf(a) : -fabsf(a))

LAPACK_KERNEL void sgeql2_(const int *m, const int *n, float *a, const int *lda, float *tau,
             float *work, int *info) {
  /* SGEQL2: Compute QL factorization A = Q*L
   * where L is lower trapezoidal and Q is orthogonal
   * Factorization proceeds from bottom-right to top-left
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

  // Process columns from right to left
  for (int i = k - 1; i >= 0; i--) {
    int col = nn - k + i; // Current column index

    // Generate elementary reflector H(i) to annihilate A(0:m-k+i-1,col)
    float alpha = a[(mm - k + i) + col * ldaa];
    float norm = 0.0f;

    for (int j = 0; j <= mm - k + i; j++) {
      norm += a[j + col * ldaa] * a[j + col * ldaa];
    }
    norm = sqrtf(norm);

    if (norm != 0.0f) {
      float beta = -SIGN(norm, alpha);
      tau[i] = (beta - alpha) / beta;

      for (int j = 0; j <= mm - k + i; j++) {
        a[j + col * ldaa] /= (alpha - beta);
      }
      a[(mm - k + i) + col * ldaa] = beta;

      // Apply H(i) to A(0:m-k+i,0:col-1) from the left
      for (int j = 0; j < col; j++) {
        float sum = 0.0f;
        for (int l = 0; l <= mm - k + i; l++) {
          sum += a[l + col * ldaa] * a[l + j * ldaa];
        }
        sum *= tau[i];
        for (int l = 0; l <= mm - k + i; l++) {
          a[l + j * ldaa] -= sum * a[l + col * ldaa];
        }
      }
    } else {
      tau[i] = 0.0f;
    }
  }
}

