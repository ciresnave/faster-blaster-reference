/* dormqr - Apply orthogonal matrix Q from QR factorization to matrix C (double
 * precision) */
#include <math.h>
#include <string.h>

LAPACK_KERNEL void dormqr_(const char *side, const char *trans, const int *m, const int *n,
             const int *k, const double *A, const int *lda, const double *tau,
             double *C, const int *ldc, double *work, const int *lwork,
             int *info) {
  int nq, nw, i, j, l;
  double sum;
  int is_left = (side[0] == 'L' || side[0] == 'l');
  int is_notrans = (trans[0] == 'N' || trans[0] == 'n');

  *info = 0;

  /* Error checking */
  if (*m < 0) {
    *info = -3;
    return;
  }
  if (*n < 0) {
    *info = -4;
    return;
  }
  if (*k < 0 || *k > (is_left ? *m : *n)) {
    *info = -5;
    return;
  }
  if (*lda < (*m > 1 ? *m : 1)) {
    *info = -7;
    return;
  }
  if (*ldc < (*m > 1 ? *m : 1)) {
    *info = -10;
    return;
  }

  /* Determine dimensions */
  nq = is_left ? *m : *n;
  nw = (is_left && is_notrans) ? *n : (*m);
  if (!is_left && is_notrans)
    nw = *m;
  if (!is_left && !is_notrans)
    nw = *n;

  /* lwork query */
  if (*lwork == -1) {
    work[0] = (double)(nw * 32);
    return;
  }

  if (*lwork < nw) {
    *info = -12;
    return;
  }
  if (*m == 0 || *n == 0 || *k == 0)
    return;

  /* Apply Q from left side */
  if (is_left) {
    if (is_notrans) {
      /* Apply Q forward: Q*C */
      for (i = 0; i < *k; i++) {
        if (tau[i] == 0.0)
          continue;

        for (j = 0; j < *n; j++) {
          sum = C[i + j * *ldc];
          for (l = i + 1; l < *m; l++) {
            sum += A[l + i * *lda] * C[l + j * *ldc];
          }
          sum *= tau[i];

          C[i + j * *ldc] -= sum;
          for (l = i + 1; l < *m; l++) {
            C[l + j * *ldc] -= sum * A[l + i * *lda];
          }
        }
      }
    } else {
      /* Apply Q^T backward: Q^T*C */
      for (i = *k - 1; i >= 0; i--) {
        if (tau[i] == 0.0)
          continue;

        for (j = 0; j < *n; j++) {
          sum = C[i + j * *ldc];
          for (l = i + 1; l < *m; l++) {
            sum += A[l + i * *lda] * C[l + j * *ldc];
          }
          sum *= tau[i];

          C[i + j * *ldc] -= sum;
          for (l = i + 1; l < *m; l++) {
            C[l + j * *ldc] -= sum * A[l + i * *lda];
          }
        }
      }
    }
  } else {
    /* Apply Q from right side */
    if (is_notrans) {
      /* Apply Q backward: C*Q */
      for (i = *k - 1; i >= 0; i--) {
        if (tau[i] == 0.0)
          continue;

        for (j = 0; j < *m; j++) {
          sum = C[j + i * *ldc];
          for (l = i + 1; l < *n; l++) {
            sum += C[j + l * *ldc] * A[l + i * *lda];
          }
          sum *= tau[i];

          C[j + i * *ldc] -= sum;
          for (l = i + 1; l < *n; l++) {
            C[j + l * *ldc] -= sum * A[l + i * *lda];
          }
        }
      }
    } else {
      /* Apply Q^T forward: C*Q^T */
      for (i = 0; i < *k; i++) {
        if (tau[i] == 0.0)
          continue;

        for (j = 0; j < *m; j++) {
          sum = C[j + i * *ldc];
          for (l = i + 1; l < *n; l++) {
            sum += C[j + l * *ldc] * A[l + i * *lda];
          }
          sum *= tau[i];

          C[j + i * *ldc] -= sum;
          for (l = i + 1; l < *n; l++) {
            C[j + l * *ldc] -= sum * A[l + i * *lda];
          }
        }
      }
    }
  }
}

