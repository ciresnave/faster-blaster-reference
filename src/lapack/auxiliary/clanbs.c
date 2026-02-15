/* clanbs - Compute norm of complex band symmetric matrix */
#include "blas_complex.h"
#include <blas_reference.h>
#include <ctype.h>
#include <math.h>
LAPACK_AUX float clanbs_(char *norm, char *uplo, int *n, int *kd, float *ab, int *ldab,
              float *work) {
  int nn = *n, kd_val = *kd, ldab_val = *ldab;
  char norm_type = toupper(*norm);
  char uplo_type = toupper(*uplo);

  if (nn == 0 || kd_val < 0)
    return 0.0f;

  float value = 0.0f;

  if (norm_type == 'M') {
    // Max absolute value
    for (int j = 0; j < nn; j++) {
      int k_start = (kd_val - j > 0) ? kd_val - j : 0;
      int k_end = (kd_val + 1 < nn - j) ? kd_val + 1 : nn - j;
      for (int k = k_start; k < k_end; k++) {
        int idx = 2 * (k + j * ldab_val);
        float abs_val = sqrtf(ab[idx] * ab[idx] + ab[idx + 1] * ab[idx + 1]);
        if (abs_val > value)
          value = abs_val;
      }
    }
  } else if (norm_type == '1' || norm_type == 'O' || norm_type == 'I') {
    // 1-norm or inf-norm (same for symmetric)
    for (int j = 0; j < nn; j++) {
      float col_sum = 0.0f;
      int k_start = (kd_val - j > 0) ? kd_val - j : 0;
      int k_end = (kd_val + 1 < nn - j) ? kd_val + 1 : nn - j;
      for (int k = k_start; k < k_end; k++) {
        int idx = 2 * (k + j * ldab_val);
        col_sum += sqrtf(ab[idx] * ab[idx] + ab[idx + 1] * ab[idx + 1]);
      }
      if (col_sum > value)
        value = col_sum;
    }
  } else if (norm_type == 'F' || norm_type == 'E') {
    // Frobenius norm
    float scale = 0.0f, sum = 1.0f;
    for (int j = 0; j < nn; j++) {
      int k_start = (kd_val - j > 0) ? kd_val - j : 0;
      int k_end = (kd_val + 1 < nn - j) ? kd_val + 1 : nn - j;
      for (int k = k_start; k < k_end; k++) {
        int idx = 2 * (k + j * ldab_val);
        float re = ab[idx], im = ab[idx + 1];
        if (re != 0.0f) {
          float absxi = fabsf(re);
          if (scale < absxi) {
            float temp = scale / absxi;
            sum = 1.0f + sum * temp * temp;
            scale = absxi;
          } else {
            float temp = absxi / scale;
            sum += temp * temp;
          }
        }
        if (im != 0.0f) {
          float absxi = fabsf(im);
          if (scale < absxi) {
            float temp = scale / absxi;
            sum = 1.0f + sum * temp * temp;
            scale = absxi;
          } else {
            float temp = absxi / scale;
            sum += temp * temp;
          }
        }
      }
    }
    value = scale * sqrtf(sum);
  }

  return value;
}


