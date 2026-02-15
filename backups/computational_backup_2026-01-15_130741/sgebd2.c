/* SGEBD2: Bidiagonal reduction unblocked (single) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))
#define MIN(a, b) (((a) < (b)) ? (a) : (b))
#define SIGN(a, b) (((b) >= 0) ? fabs(a) : -fabs(a))

LAPACK_KERNEL void sgebd2_(const int *m, const int *n, float *a, const int *lda, float *d,
             float *e, float *tauq, float *taup, float *work, int *info) {
  /* SGEBD2: Reduce matrix to bidiagonal form: A = Q*B*P^T
   * Unblocked version for small matrices
   */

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
    // Generate elementary reflector H(i) to annihilate A(i+1:m,i)
    float alpha = a[i + i * ldaa];
    float norm = 0.0f;
    for (int k = i; k < mm; k++) {
      norm += a[k + i * ldaa] * a[k + i * ldaa];
    }
    norm = sqrtf(norm);

    if (norm != 0.0f) {
      float beta = -SIGN(norm, alpha);
      tauq[i] = (beta - alpha) / beta;

      for (int k = i; k < mm; k++) {
        a[k + i * ldaa] /= (alpha - beta);
      }
      a[i + i * ldaa] = beta;
    } else {
      tauq[i] = 0.0f;
    }
    d[i] = a[i + i * ldaa];

    if (i < nn - 1) {
      // Apply H(i) to A(i:m,i+1:n) from left
      for (int j = i + 1; j < nn; j++) {
        float sum = 0.0f;
        for (int k = i; k < mm; k++) {
          sum += a[k + i * ldaa] * a[k + j * ldaa];
        }
        sum *= tauq[i];
        for (int k = i; k < mm; k++) {
          a[k + j * ldaa] -= sum * a[k + i * ldaa];
        }
      }

      // Generate elementary reflector G(i) to annihilate A(i,i+2:n)
      alpha = a[i + (i + 1) * ldaa];
      norm = 0.0f;
      for (int k = i + 1; k < nn; k++) {
        norm += a[i + k * ldaa] * a[i + k * ldaa];
      }
      norm = sqrtf(norm);

      if (norm != 0.0f) {
        float beta = -SIGN(norm, alpha);
        taup[i] = (beta - alpha) / beta;

        for (int k = i + 1; k < nn; k++) {
          a[i + k * ldaa] /= (alpha - beta);
        }
        a[i + (i + 1) * ldaa] = beta;
      } else {
        taup[i] = 0.0f;
      }
      e[i] = a[i + (i + 1) * ldaa];

      // Apply G(i) to A(i+1:m,i+1:n) from right
      for (int k = i + 1; k < mm; k++) {
        float sum = 0.0f;
        for (int j = i + 1; j < nn; j++) {
          sum += a[i + j * ldaa] * a[k + j * ldaa];
        }
        sum *= taup[i];
        for (int j = i + 1; j < nn; j++) {
          a[k + j * ldaa] -= sum * a[i + j * ldaa];
        }
      }
    } else {
      taup[i] = 0.0f;
      e[i] = 0.0f;
    }
  }
}

