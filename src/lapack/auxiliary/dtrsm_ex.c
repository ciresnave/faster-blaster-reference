/* dtrsm_ex - Extended triangular solve B := alpha*inv(A)*B or B :=
 * alpha*B*inv(A) */
#include <ctype.h>
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX void dtrsm_ex_(char *side, char *uplo, char *transa, char *diag,
                             int *m, int *n, double *alpha, double *a, int *lda,
                             double *b, int *ldb, int *info) {
  if (!a || !b) {
    *info = -1;
    return;
  }
  *info = 0;

  int mm = *m, nn = *n, ldaa = *lda, ldbb = *ldb;
  char sd = toupper(*side);
  char up = toupper(*uplo);
  char tr = toupper(*transa);
  char di = toupper(*diag);
  double alphaa = *alpha;

  if (mm <= 0 || nn <= 0)
    return;
  if (alphaa == 0.0) {
    // B := 0
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i < mm; i++) {
        b[i + j * ldbb] = 0.0;
      }
    }
    return;
  }

  if (sd == 'L') {
    // Solve A*X = alpha*B (left side)
    if (tr == 'N') {
      // A*X = alpha*B
      if (up == 'U') {
        // Upper triangular
        for (int j = 0; j < nn; j++) {
          for (int i = 0; i < mm; i++) {
            b[i + j * ldbb] *= alphaa;
          }
          for (int k = mm - 1; k >= 0; k--) {
            double akk = (di == 'U') ? 1.0 : a[k + k * ldaa];
            if (fabs(akk) < 1e-14) {
              *info = k + 1;
              return;
            }
            b[k + j * ldbb] /= akk;
            for (int i = 0; i < k; i++) {
              b[i + j * ldbb] -= a[i + k * ldaa] * b[k + j * ldbb];
            }
          }
        }
      } else {
        // Lower triangular
        for (int j = 0; j < nn; j++) {
          for (int i = 0; i < mm; i++) {
            b[i + j * ldbb] *= alphaa;
          }
          for (int k = 0; k < mm; k++) {
            double akk = (di == 'U') ? 1.0 : a[k + k * ldaa];
            if (fabs(akk) < 1e-14) {
              *info = k + 1;
              return;
            }
            b[k + j * ldbb] /= akk;
            for (int i = k + 1; i < mm; i++) {
              b[i + j * ldbb] -= a[i + k * ldaa] * b[k + j * ldbb];
            }
          }
        }
      }
    }
  } else {
    // Solve X*A = alpha*B (right side)
    if (tr == 'N') {
      if (up == 'U') {
        for (int j = 0; j < nn; j++) {
          double ajj = (di == 'U') ? 1.0 : a[j + j * ldaa];
          if (fabs(ajj) < 1e-14) {
            *info = j + 1;
            return;
          }
          for (int i = 0; i < mm; i++) {
            b[i + j * ldbb] = alphaa * b[i + j * ldbb] / ajj;
          }
          for (int k = j + 1; k < nn; k++) {
            for (int i = 0; i < mm; i++) {
              b[i + k * ldbb] -= a[j + k * ldaa] * b[i + j * ldbb];
            }
          }
        }
      }
    }
  }
}


