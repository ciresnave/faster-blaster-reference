/* cgbequ - Compute row and column scaling for general band matrix equilibration
 */
#include <math.h>

LAPACK_AUX void cgbequ_(int *m, int *n, int *kl, int *ku, float *ab,
                           int *ldab, float *r, float *c, float *rowcnd,
                           float *colcnd, float *amax, int *info) {
  int mm = *m, nn = *n, kl_val = *kl, ku_val = *ku, ldab_val = *ldab;
  *info = 0;

  if (mm < 0) {
    *info = -1;
    return;
  }
  if (nn < 0) {
    *info = -2;
    return;
  }
  if (kl_val < 0) {
    *info = -3;
    return;
  }
  if (ku_val < 0) {
    *info = -4;
    return;
  }
  if (ldab_val < kl_val + ku_val + 1) {
    *info = -6;
    return;
  }

  if (mm == 0 || nn == 0) {
    *rowcnd = 1.0f;
    *colcnd = 1.0f;
    *amax = 0.0f;
    return;
  }

  // Compute row scale factors
  for (int i = 0; i < mm; i++)
    r[i] = 0.0f;

  for (int j = 0; j < nn; j++) {
    int i_start = (j - ku_val > 0) ? j - ku_val : 0;
    int i_end = (j + kl_val < mm) ? j + kl_val + 1 : mm;
    for (int i = i_start; i < i_end; i++) {
      int k = ku_val + i - j; // Row index in band storage
      int idx = 2 * (k + j * ldab_val);
      float abs_val = sqrtf(ab[idx] * ab[idx] + ab[idx + 1] * ab[idx + 1]);
      if (abs_val > r[i])
        r[i] = abs_val;
    }
  }

  // Find minimum and maximum row scale factors
  float rcmin = r[0], rcmax = r[0];
  for (int i = 0; i < mm; i++) {
    if (r[i] < rcmin)
      rcmin = r[i];
    if (r[i] > rcmax)
      rcmax = r[i];
  }
  *amax = rcmax;

  if (rcmin == 0.0f) {
    *info = 1; // Matrix has a zero row
    for (int i = 0; i < mm; i++)
      r[i] = 1.0f;
    for (int j = 0; j < nn; j++)
      c[j] = 1.0f;
    *rowcnd = 0.0f;
    *colcnd = 1.0f;
    return;
  }

  // Invert row scales
  for (int i = 0; i < mm; i++)
    r[i] = 1.0f / r[i];
  *rowcnd = rcmin / rcmax;

  // Compute column scale factors
  for (int j = 0; j < nn; j++)
    c[j] = 0.0f;

  for (int j = 0; j < nn; j++) {
    int i_start = (j - ku_val > 0) ? j - ku_val : 0;
    int i_end = (j + kl_val < mm) ? j + kl_val + 1 : mm;
    for (int i = i_start; i < i_end; i++) {
      int k = ku_val + i - j;
      int idx = 2 * (k + j * ldab_val);
      float abs_val = sqrtf(ab[idx] * ab[idx] + ab[idx + 1] * ab[idx + 1]);
      float scaled_val = abs_val * r[i];
      if (scaled_val > c[j])
        c[j] = scaled_val;
    }
  }

  rcmin = c[0];
  rcmax = c[0];
  for (int j = 0; j < nn; j++) {
    if (c[j] < rcmin)
      rcmin = c[j];
    if (c[j] > rcmax)
      rcmax = c[j];
  }

  if (rcmin == 0.0f) {
    *info = 2; // Matrix has a zero column
    for (int j = 0; j < nn; j++)
      c[j] = 1.0f;
    *colcnd = 0.0f;
    return;
  }

  for (int j = 0; j < nn; j++)
    c[j] = 1.0f / c[j];
  *colcnd = rcmin / rcmax;
}


