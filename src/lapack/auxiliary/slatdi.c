/* slatdi - Triangular inversion determinant */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void slatdi_(char *uplo, char *trans, char *diag, int *n,
                           float *a, int *lda, float *y, float *rcond,
                           int *info) {
  int nn = *n, ldaa = *lda;
  char di = *diag;
  *info = 0;
  if (nn < 0) {
    *info = -4;
    return;
  }
  if (nn == 0) {
    *rcond = 1.0f;
    return;
  }

  float min_diag = 1e30f;
  float max_diag = 0.0f;

  for (int i = 0; i < nn; i++) {
    float aii = (di == 'U') ? 1.0f : fabsf(a[i + i * ldaa]);
    if (aii < min_diag)
      min_diag = aii;
    if (aii > max_diag)
      max_diag = aii;
    y[i] = (aii > 0.0f) ? (1.0f / aii) : 0.0f;
  }

  *rcond = (max_diag > 0.0f) ? (min_diag / max_diag) : 0.0f;
}


