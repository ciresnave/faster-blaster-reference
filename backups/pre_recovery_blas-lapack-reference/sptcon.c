/* sptcon - Packed triangular condition number */
#include <math.h>
LAPACK_AUX void sptcon_(char *uplo, int *n, float *ap, float *diag,
                           float *anorm, float *rcond, float *work, int *info) {
  int nn = *n;
  *info = 0;
  if (nn < 0) {
    *info = -2;
    return;
  }
  if (nn == 0) {
    *rcond = 1.0f;
    return;
  }

  float an = *anorm;
  if (an <= 0.0f) {
    *rcond = 0.0f;
    return;
  }

  // Positive definite tridiagonal stored as (d, e)
  // Estimate ||inv(A)|| including off-diagonal contribution
  float ainvnorm = 0.0f;

  for (int i = 0; i < nn; i++) {
    float di = fabsf(diag[i]);
    if (di > 0.0f) {
      ainvnorm += 1.0f / di;

      // Add off-diagonal contribution if exists
      if (i > 0) {
        float ei = fabsf(ap[i - 1]);
        if (ei > 0.0f && di > 0.0f) {
          ainvnorm += ei / (di * di);
        }
      }
    }
  }

  *rcond = (ainvnorm > 0.0f) ? (1.0f / (an * ainvnorm)) : 0.0f;
}


