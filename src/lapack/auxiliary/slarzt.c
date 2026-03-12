/* slarzt - Form triangular factor T of block reflector */
#include <string.h>
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void slarzt_(char *direct, char *storev, int *n, int *k, float *v,
                           int *ldv, float *tau, float *t, int *ldt) {
  if (!direct || !storev || !n || !k || !v || !ldv || !tau || !t || !ldt)
    return;

  int nn = *n, kk = *k, ldv_val = *ldv, ldt_val = *ldt;
  int forward = (*direct == 'F' || *direct == 'f');
  int columnwise = (*storev == 'C' || *storev == 'c');

  if (nn <= 0 || kk <= 0)
    return;

  // Initialize T to zero
  for (int j = 0; j < kk; j++) {
    for (int i = 0; i < kk; i++) {
      t[i + j * ldt_val] = 0.0f;
    }
  }

  if (forward) {
    // Forward direction: T is upper triangular
    for (int i = 0; i < kk; i++) {
      if (tau[i] == 0.0f)
        continue;

      // T(i,i) = tau(i)
      t[i + i * ldt_val] = tau[i];

      // T(1:i-1,i) = -tau(i) * V(i+1:n,1:i-1)^T * V(i+1:n,i)
      for (int j = 0; j < i; j++) {
        float sum = 0.0f;
        if (columnwise) {
          for (int l = i; l < nn; l++) {
            sum += v[l + j * ldv_val] * v[l + i * ldv_val];
          }
        } else {
          for (int l = i; l < nn; l++) {
            sum += v[j + l * ldv_val] * v[i + l * ldv_val];
          }
        }
        t[j + i * ldt_val] = -tau[i] * sum;
      }
    }
  } else {
    // Backward direction: T is lower triangular
    for (int i = kk - 1; i >= 0; i--) {
      if (tau[i] == 0.0f)
        continue;

      t[i + i * ldt_val] = tau[i];

      for (int j = i + 1; j < kk; j++) {
        float sum = 0.0f;
        if (columnwise) {
          for (int l = 0; l <= i; l++) {
            sum += v[l + j * ldv_val] * v[l + i * ldv_val];
          }
        } else {
          for (int l = 0; l <= i; l++) {
            sum += v[j + l * ldv_val] * v[i + l * ldv_val];
          }
        }
        t[j + i * ldt_val] = -tau[i] * sum;
      }
    }
  }
}



