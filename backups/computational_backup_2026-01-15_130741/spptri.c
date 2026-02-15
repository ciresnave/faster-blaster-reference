/* SPPTRI: Invert packed positive definite matrix using Cholesky (single) */
#include <math.h>
#include <string.h>

extern void stptri_(const char *uplo, const char *diag, const int *n, float *ap,
                    int *info);

LAPACK_KERNEL void spptri_(const char *uplo, const int *n, float *ap, int *info) {
  /* SPPTRI: Compute inverse of packed positive definite matrix
   * using Cholesky factorization from PPTRF
   * A^{-1} = (U^T*U)^{-1} = U^{-1}*U^{-T} or (L*L^T)^{-1} = L^{-T}*L^{-1}
   */

  int nn = *n;
  char uplo_val = *uplo;

  *info = 0;

  if (nn < 0) {
    *info = -2;
    return;
  }

  if (nn == 0)
    return;

  // Invert triangular factor
  char diag = 'N';
  stptri_(&uplo_val, &diag, &nn, ap, info);
  if (*info != 0)
    return;

  // Form inv(U)*inv(U)^T or inv(L)^T*inv(L)
  if (uplo_val == 'U' || uplo_val == 'u') {
    // Upper: compute U^{-1} * U^{-T}
    int jj = 0;
    for (int j = 0; j < nn; j++) {
      float ajj = ap[jj];

      // Compute U(j,j:n-1)^T * U(j,j:n-1) and store in upper triangle
      for (int i = 0; i <= j; i++) {
        int ji = (i < j) ? (j * (j + 1) / 2 + i) : (i * (i + 1) / 2 + j);
        float sum = 0.0f;

        for (int k = j; k < nn; k++) {
          int ki = (i < k) ? (k * (k + 1) / 2 + i) : (i * (i + 1) / 2 + k);
          int kj = (j < k) ? (k * (k + 1) / 2 + j) : (j * (j + 1) / 2 + k);
          sum += ap[ki] * ap[kj];
        }
        ap[ji] = sum;
      }
      jj += j + 2;
    }
  } else {
    // Lower: compute L^{-T} * L^{-1}
    int jj = 0;
    for (int j = 0; j < nn; j++) {
      float ajj = ap[jj];

      for (int i = j; i < nn; i++) {
        float sum = 0.0f;
        int end_k = (i < j) ? j : i;

        for (int k = 0; k <= j; k++) {
          int kj = jj - j + k;
          int ki = jj + (i - j) - j + k;
          if (i != j) {
            ki = jj + (i - j) * (i + j + 1) / 2 - j + k;
          }
          sum += ap[kj] * ap[ki];
        }
        ap[jj + i - j] = sum;
      }
      jj += nn - j;
    }
  }
}

