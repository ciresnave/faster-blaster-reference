/* spcon - Permuted matrix condition number */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void spcon_(char *uplo, int *n, float *ap, int *ipiv,
                          float *anorm, float *rcond, float *work, int *iwork,
                          int *info) {
  int nn = *n;
  char up = *uplo;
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

  // Estimate ||inv(A)|| using Bunch-Kaufman structure
  float ainvnorm = 0.0f;
  int k = 0;

  while (k < nn) {
    if (ipiv[k] > 0) {
      // 1x1 block
      int idx =
          (up == 'U') ? (k + k * (k + 1) / 2) : (k + (2 * nn - k - 1) * k / 2);
      float akk = fabsf(ap[idx]);
      if (akk > 0.0f)
        ainvnorm += 1.0f / akk;
      k++;
    } else {
      // 2x2 block
      int idx1 =
          (up == 'U') ? (k + k * (k + 1) / 2) : (k + (2 * nn - k - 1) * k / 2);
      int idx2 = (up == 'U') ? ((k + 1) + (k + 1) * (k + 2) / 2)
                             : ((k + 1) + (2 * nn - k - 2) * (k + 1) / 2);
      float akk = fabsf(ap[idx1]);
      float akp = fabsf(ap[idx2]);
      float avg = (akk + akp) / 2.0f;
      if (avg > 0.0f)
        ainvnorm += 2.0f / avg;
      k += 2;
    }
  }

  *rcond = (ainvnorm > 0.0f) ? (1.0f / (an * ainvnorm)) : 0.0f;
}


