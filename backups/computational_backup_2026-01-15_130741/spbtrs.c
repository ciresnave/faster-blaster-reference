/* SPBTRS: Solve banded positive definite system using Cholesky factorization
 * (single) */
#include <math.h>
#include <string.h>

#define MIN(a, b) (((a) < (b)) ? (a) : (b))
#define MAX(a, b) (((a) > (b)) ? (a) : (b))

LAPACK_KERNEL void spbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs,
             const float *ab, const int *ldab, float *b, const int *ldb,
             int *info) {
  /* SPBTRS: Solve A*X = B using Cholesky factorization of banded matrix
   * A = U^T*U or A = L*L^T stored in ab
   */

  int nn = *n;
  int kdd = *kd;
  int nrhs_val = *nrhs;
  int ldabb = *ldab;
  int ldbb = *ldb;
  char uplo_val = *uplo;

  *info = 0;

  if (nn < 0) {
    *info = -2;
    return;
  } else if (kdd < 0) {
    *info = -3;
    return;
  } else if (nrhs_val < 0) {
    *info = -4;
    return;
  } else if (ldabb < kdd + 1) {
    *info = -6;
    return;
  } else if (ldbb < MAX(1, nn)) {
    *info = -8;
    return;
  }

  if (nn == 0 || nrhs_val == 0)
    return;

  if (uplo_val == 'U' || uplo_val == 'u') {
    // Solve U^T * X = B
    for (int k = 0; k < nrhs_val; k++) {
      for (int j = 0; j < nn; j++) {
        float bjk = b[j + k * ldbb];
        int i_start = MAX(0, j - kdd);
        for (int i = i_start; i < j; i++) {
          bjk -= ab[kdd + i - j + j * ldabb] * b[i + k * ldbb];
        }
        b[j + k * ldbb] = bjk / ab[kdd + j * ldabb];
      }
    }

    // Solve U * X = Y
    for (int k = 0; k < nrhs_val; k++) {
      for (int j = nn - 1; j >= 0; j--) {
        float bjk = b[j + k * ldbb] / ab[kdd + j * ldabb];
        b[j + k * ldbb] = bjk;
        int i_end = MIN(nn, j + kdd + 1);
        for (int i = j + 1; i < i_end; i++) {
          b[i + k * ldbb] -= ab[kdd + j - i + i * ldabb] * bjk;
        }
      }
    }
  } else {
    // Solve L * X = B
    for (int k = 0; k < nrhs_val; k++) {
      for (int j = 0; j < nn; j++) {
        float bjk = b[j + k * ldbb] / ab[0 + j * ldabb];
        b[j + k * ldbb] = bjk;
        int i_end = MIN(nn, j + kdd + 1);
        for (int i = j + 1; i < i_end; i++) {
          b[i + k * ldbb] -= ab[i - j + j * ldabb] * bjk;
        }
      }
    }

    // Solve L^T * X = Y
    for (int k = 0; k < nrhs_val; k++) {
      for (int j = nn - 1; j >= 0; j--) {
        float bjk = b[j + k * ldbb];
        int i_start = MAX(0, j - kdd);
        for (int i = j + 1; i < MIN(nn, j + kdd + 1); i++) {
          bjk -= ab[i - j + j * ldabb] * b[i + k * ldbb];
        }
        b[j + k * ldbb] = bjk / ab[0 + j * ldabb];
      }
    }
  }
}

