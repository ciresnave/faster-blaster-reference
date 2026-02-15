/* SGERQ2: RQ factorization unblocked (single) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))
#define MIN(a, b) (((a) < (b)) ? (a) : (b))
#define SIGN(a, b) (((b) >= 0) ? fabsf(a) : -fabsf(a))

LAPACK_KERNEL void sgerq2_(const int *m, const int *n, float *a, const int *lda, float *tau,
             float *work, int *info) {
  /* SGERQ2: Compute RQ factorization A = R*Q
   * where R is upper trapezoidal and Q is orthogonal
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

  // Process rows from bottom to top
  for (int i = k - 1; i >= 0; i--) {
    int row = mm - k + i; // Current row index

    // Generate elementary reflector H(i) to annihilate A(row,0:n-k+i-1)
    float alpha = a[row + (nn - k + i) * ldaa];
    float norm = 0.0f;

    for (int j = nn - k + i; j < nn; j++) {
      norm += a[row + j * ldaa] * a[row + j * ldaa];
    }
    norm = sqrtf(norm);

    if (norm != 0.0f) {
      float beta = -SIGN(norm, alpha);
      tau[i] = (beta - alpha) / beta;

      for (int j = nn - k + i; j < nn; j++) {
        a[row + j * ldaa] /= (alpha - beta);
      }
      a[row + (nn - k + i) * ldaa] = beta;

      // Apply H(i) to A(0:row-1,n-k+i:n) from the right
      for (int j = 0; j < row; j++) {
        float sum = 0.0f;
        for (int l = nn - k + i; l < nn; l++) {
          sum += a[j + l * ldaa] * a[row + l * ldaa];
        }
        sum *= tau[i];
        for (int l = nn - k + i; l < nn; l++) {
          a[j + l * ldaa] -= sum * a[row + l * ldaa];
        }
      }
    } else {
      tau[i] = 0.0f;
    }
  }
}

