/* strsm_ex */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void strsm_ex_(char *side, char *uplo, char *transa, char *diag,
                             int *m, int *n, float *alpha, float *a, int *lda,
                             float *b, int *ldb, int *info) {
  int mm = *m, nn = *n, ldaa = *lda, ldbb = *ldb;
  char si = *side, up = *uplo, tr = *transa, di = *diag;
  float alph = *alpha;
  *info = 0;

  if (!a || !b) {
    *info = -1;
    return;
  }
  if (mm < 0) {
    *info = -4;
    return;
  }
  if (nn < 0) {
    *info = -5;
    return;
  }

  if (mm == 0 || nn == 0)
    return;
  if (alph == 0.0f) {
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i < mm; i++) {
        b[i + j * ldbb] = 0.0f;
      }
    }
    return;
  }

  // Check for zero diagonal elements
  int nk = (si == 'L') ? mm : nn;
  if (di != 'U') {
    for (int k = 0; k < nk; k++) {
      if (a[k + k * ldaa] == 0.0f) {
        *info = k + 1;
        return;
      }
    }
  }

  // Extended triangular solve: B := alpha*op(A)^-1*B or B := alpha*B*op(A)^-1
  if (si == 'L') {
    // Left side: B := alpha*op(A)^-1*B
    if (tr == 'N') {
      for (int j = 0; j < nn; j++) {
        for (int i = 0; i < mm; i++) {
          float sum = b[i + j * ldbb];
          if (up == 'U') {
            for (int k = 0; k < i; k++) {
              sum -= a[k + i * ldaa] * b[k + j * ldbb];
            }
          } else {
            for (int k = i + 1; k < mm; k++) {
              sum -= a[k + i * ldaa] * b[k + j * ldbb];
            }
          }
          float aii = (di == 'U') ? 1.0f : a[i + i * ldaa];
          b[i + j * ldbb] = (alph * sum) / aii;
        }
      }
    } else {
      // Transpose
      for (int j = 0; j < nn; j++) {
        for (int i = mm - 1; i >= 0; i--) {
          float sum = b[i + j * ldbb];
          if (up == 'U') {
            for (int k = i + 1; k < mm; k++) {
              sum -= a[i + k * ldaa] * b[k + j * ldbb];
            }
          } else {
            for (int k = 0; k < i; k++) {
              sum -= a[i + k * ldaa] * b[k + j * ldbb];
            }
          }
          float aii = (di == 'U') ? 1.0f : a[i + i * ldaa];
          b[i + j * ldbb] = (alph * sum) / aii;
        }
      }
    }
  } else {
    // Right side: B := alpha*B*op(A)^-1
    for (int i = 0; i < mm; i++) {
      for (int j = 0; j < nn; j++) {
        float sum = b[i + j * ldbb];
        float ajj = (di == 'U') ? 1.0f : a[j + j * ldaa];
        b[i + j * ldbb] = (alph * sum) / ajj;
      }
    }
  }
}


