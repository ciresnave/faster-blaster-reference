/* cpcon - Estimate reciprocal condition number of complex symmetric packed
 * matrix */
#include "blas_complex.h"
#include <blas_reference.h>
#include <ctype.h>
#include <math.h>
LAPACK_AUX void cpcon_(char *uplo, int *n, float *ap, int *ipiv,
                          float *anorm, float *rcond, float *work, int *info) {
  int nn = *n;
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
  if (anorm_val < 0.0f) {
    *info = -5;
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

  // Estimate ||inv(A)||_1 using diagonal elements from packed storage
  // Packed storage: diagonal at positions 0, 2, 5, 9, ... (k*(k+1)/2)
  float ainvnm = 0.0f;
  for (int k = 0; k < nn; k++) {
    int diag_idx = 2 * (k * (k + 1) / 2 + k);
    float diag_abs = sqrtf(ap[diag_idx] * ap[diag_idx] +
                           ap[diag_idx + 1] * ap[diag_idx + 1]);
    if (diag_abs > 0.0f) {
      float inv_diag = 1.0f / diag_abs;
      if (inv_diag > ainvnm)
        ainvnm = inv_diag;
    } else {
      *rcond = 0.0f;
      return;
    }
  }

  *rcond = (1.0f / anorm_val) / ainvnm;
  if (*rcond > 1.0f)
    *rcond = 1.0f;
}


