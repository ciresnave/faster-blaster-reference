/* dormqr - Apply orthogonal matrix Q from QR factorization to matrix C (double
 * precision) */
#include <blas_reference.h>
#include <string.h>

LAPACK_KERNEL FBR_EXPORT void dormqr_(char *side, char *trans, int *m, int *n,
             int *k, double *A, int *lda, double *tau,
             double *C, int *ldc, double *work, int *lwork,
             int *info) {
    int i, j, l;
    int is_left;
    int is_notrans;
    int nq;
    int nw;
    int required_lda;
    int required_ldc;
    int required_lwork;
    double sum;

    *info = 0;

    if (!side || (*side != 'L' && *side != 'l' && *side != 'R' && *side != 'r')) {
        *info = -1;
        return;
    }
    if (!trans || (*trans != 'N' && *trans != 'n' && *trans != 'T' && *trans != 't')) {
        *info = -2;
        return;
    }

    is_left = (*side == 'L' || *side == 'l');
    is_notrans = (*trans == 'N' || *trans == 'n');
    nq = is_left ? *m : *n;
    nw = is_left ? *n : *m;
    required_lda = (nq > 1) ? nq : 1;
    required_ldc = (*m > 1) ? *m : 1;
    required_lwork = (nw > 1) ? nw : 1;

    /* Error checking */
    if (*m < 0) {
        *info = -3;
        return;
    }
  if (*n < 0) {
    *info = -4;
    return;
  }
  if (*k < 0 || *k > nq) {
      *info = -5;
      return;
  }
  if (*lda < required_lda) {
      *info = -7;
      return;
  }
  if (*ldc < required_ldc) {
      *info = -10;
      return;
  }

  /* lwork query */
  if (*lwork == -1) {
      if (work) {
          work[0] = (double)required_lwork;
      }
    return;
  }

  if (*lwork < required_lwork) {
      *info = -12;
      return;
  }
  if (*m == 0 || *n == 0 || *k == 0)
    return;

  /* Apply Q from left side */
  if (is_left) {
    if (is_notrans) {
      /* Apply Q forward: Q*C */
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
    } else {
      /* Apply Q^T backward: Q^T*C */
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
    }
  } else {
    /* Apply Q from right side */
    if (is_notrans) {
      /* Apply Q backward: C*Q */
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
    } else {
      /* Apply Q^T forward: C*Q^T */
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
    }
  }
}
