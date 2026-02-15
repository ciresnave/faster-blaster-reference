/* SPPTRS: Solve packed positive definite system (single) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))

LAPACK_KERNEL void spptrs_(const char *uplo, const int *n, const int *nrhs, const float *ap,
             float *b, const int *ldb, int *info) {
  /* SPPTRS: Solve A*X = B using packed Cholesky factorization
   * A = U^T*U or A = L*L^T
   */

  int nn = *n;
  int nrhs_val = *nrhs;
  int ldbb = *ldb;
  char uplo_val = *uplo;

  *info = 0;

  if (nn < 0) {
    *info = -2;
    return;
  } else if (nrhs_val < 0) {
    *info = -3;
    return;
  } else if (ldbb < MAX(1, nn)) {
    *info = -6;
    return;
  }

  if (nn == 0 || nrhs_val == 0)
    return;

  if (uplo_val == 'U' || uplo_val == 'u') {
    // Solve U^T * X = B
    for (int k = 0; k < nrhs_val; k++) {
      for (int j = 0; j < nn; j++) {
        int jj = j * (j + 1) / 2 + j;
        float bjk = b[j + k * ldbb];

        for (int i = 0; i < j; i++) {
          int ji = j * (j + 1) / 2 + i;
          bjk -= ap[ji] * b[i + k * ldbb];
        }
        b[j + k * ldbb] = bjk / ap[jj];
      }
    }

    // Solve U * X = Y
    for (int k = 0; k < nrhs_val; k++) {
      for (int j = nn - 1; j >= 0; j--) {
        int jj = j * (j + 1) / 2 + j;
        float bjk = b[j + k * ldbb] / ap[jj];
        b[j + k * ldbb] = bjk;

        for (int i = 0; i < j; i++) {
          int ji = j * (j + 1) / 2 + i;
          b[i + k * ldbb] -= ap[ji] * bjk;
        }
      }
    }
  } else {
    // Lower: Solve L * X = B
    for (int k = 0; k < nrhs_val; k++) {
      int jj = 0;
      for (int j = 0; j < nn; j++) {
        float bjk = b[j + k * ldbb] / ap[jj];
        b[j + k * ldbb] = bjk;

        for (int i = j + 1; i < nn; i++) {
          b[i + k * ldbb] -= ap[jj + i - j] * bjk;
        }
        jj += nn - j;
      }
    }

    // Solve L^T * X = Y
    for (int k = 0; k < nrhs_val; k++) {
      int jj = nn * (nn + 1) / 2 - 1;
      for (int j = nn - 1; j >= 0; j--) {
        jj -= nn - j;
        float bjk = b[j + k * ldbb];

        for (int i = j + 1; i < nn; i++) {
          bjk -= ap[jj + i - j] * b[i + k * ldbb];
        }
        b[j + k * ldbb] = bjk / ap[jj];
      }
    }
  }
}

