/* STPTRS: Solve packed triangular system (single) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))

LAPACK_KERNEL void stptrs_(const char *uplo, const char *trans, const char *diag,
             const int *n, const int *nrhs, const float *ap, float *b,
             const int *ldb, int *info) {
  /* STPTRS: Solve A*X = B or A^T*X = B with packed triangular A */

  int nn = *n;
  int nrhs_val = *nrhs;
  int ldbb = *ldb;
  char uplo_val = *uplo;
  char trans_val = *trans;
  char diag_val = *diag;
  int unit_diag = (diag_val == 'U' || diag_val == 'u');
  int notrans = (trans_val == 'N' || trans_val == 'n');

  *info = 0;

  if (nn < 0) {
    *info = -4;
    return;
  } else if (nrhs_val < 0) {
    *info = -5;
    return;
  } else if (ldbb < MAX(1, nn)) {
    *info = -8;
    return;
  }

  if (nn == 0 || nrhs_val == 0)
    return;

  if (uplo_val == 'U' || uplo_val == 'u') {
    if (notrans) {
      // Solve U*X = B
      for (int k = 0; k < nrhs_val; k++) {
        for (int j = nn - 1; j >= 0; j--) {
          int jj = j * (j + 1) / 2 + j;
          float bjk = b[j + k * ldbb];

          if (!unit_diag) {
            bjk /= ap[jj];
            b[j + k * ldbb] = bjk;
          }

          for (int i = 0; i < j; i++) {
            int ji = j * (j + 1) / 2 + i;
            b[i + k * ldbb] -= ap[ji] * bjk;
          }
        }
      }
    } else {
      // Solve U^T*X = B
      for (int k = 0; k < nrhs_val; k++) {
        for (int j = 0; j < nn; j++) {
          int jj = j * (j + 1) / 2 + j;
          float bjk = b[j + k * ldbb];

          for (int i = 0; i < j; i++) {
            int ji = j * (j + 1) / 2 + i;
            bjk -= ap[ji] * b[i + k * ldbb];
          }

          if (!unit_diag) {
            bjk /= ap[jj];
          }
          b[j + k * ldbb] = bjk;
        }
      }
    }
  } else {
    if (notrans) {
      // Solve L*X = B
      for (int k = 0; k < nrhs_val; k++) {
        int jj = 0;
        for (int j = 0; j < nn; j++) {
          float bjk = b[j + k * ldbb];

          if (!unit_diag) {
            bjk /= ap[jj];
            b[j + k * ldbb] = bjk;
          }

          for (int i = j + 1; i < nn; i++) {
            b[i + k * ldbb] -= ap[jj + i - j] * bjk;
          }
          jj += nn - j;
        }
      }
    } else {
      // Solve L^T*X = B
      for (int k = 0; k < nrhs_val; k++) {
        int jj = nn * (nn + 1) / 2 - 1;
        for (int j = nn - 1; j >= 0; j--) {
          jj -= nn - j;
          float bjk = b[j + k * ldbb];

          for (int i = j + 1; i < nn; i++) {
            bjk -= ap[jj + i - j] * b[i + k * ldbb];
          }

          if (!unit_diag) {
            bjk /= ap[jj];
          }
          b[j + k * ldbb] = bjk;
        }
      }
    }
  }
}

