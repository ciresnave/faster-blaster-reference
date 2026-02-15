/* cgycon - Estimate reciprocal condition number of complex symmetric matrix */
#include "blas_complex.h"
#include <blas_reference.h>
#include <ctype.h>
#include <math.h>
LAPACK_AUX void cgycon_(char *uplo, int *n, float *a, int *lda, int *ipiv,
                           float *anorm, float *rcond, float *work, int *info) {
  int nn = *n, lda_val = *lda;
  float anorm_val = *anorm;
  char uplo_type = toupper(*uplo);
  *info = 0;

  if (uplo_type != 'U' && uplo_type != 'L') {
    *info = -1;
    return;
  }
  if (nn < 0) {
    *info = -2;
    return;
  }
  if (lda_val < nn || lda_val < 1) {
    *info = -4;
    return;
  }
  if (anorm_val < 0.0f) {
    *info = -6;
    return;
  }

  *rcond = 0.0f;
  if (nn == 0) {
    *rcond = 1.0f;
    return;
  }
  if (anorm_val == 0.0f) {
    return;
  }

  // Estimate ||inv(A)||_1 using diagonal elements
  float ainvnm = 0.0f;
  for (int k = 0; k < nn; k++) {
    // Check for pivot indicating 2x2 block
    if (ipiv[k] > 0) {
      // 1x1 block
      int idx = 2 * (k + k * lda_val);
      float diag_abs = sqrtf(a[idx] * a[idx] + a[idx + 1] * a[idx + 1]);
      if (diag_abs > 0.0f) {
        float inv_diag = 1.0f / diag_abs;
        if (inv_diag > ainvnm)
          ainvnm = inv_diag;
      } else {
        *rcond = 0.0f;
        return;
      }
    } else if (k < nn - 1 && ipiv[k] < 0 && ipiv[k + 1] == ipiv[k]) {
      // 2x2 block starting at k
      int idx11 = 2 * (k + k * lda_val);
      int idx22 = 2 * ((k + 1) + (k + 1) * lda_val);
      float d11 = sqrtf(a[idx11] * a[idx11] + a[idx11 + 1] * a[idx11 + 1]);
      float d22 = sqrtf(a[idx22] * a[idx22] + a[idx22 + 1] * a[idx22 + 1]);
      float block_norm = d11 + d22;
      if (block_norm > 0.0f) {
        float inv_norm = 1.0f / block_norm;
        if (inv_norm > ainvnm)
          ainvnm = inv_norm;
      } else {
        *rcond = 0.0f;
        return;
      }
    }
  }

  *rcond = (1.0f / anorm_val) / ainvnm;
  if (*rcond > 1.0f)
    *rcond = 1.0f;
}


