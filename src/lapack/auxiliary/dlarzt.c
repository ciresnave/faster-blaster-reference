/* dlarzt - Form triangular factor T of block reflector (double) */
#include <string.h>
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dlarzt_(char *direct, char *storev, int *n, int *k,
                           double *v, int *ldv, double *tau, double *t,
                           int *ldt) {
  if (!direct || !storev || !n || !k || !v || !ldv || !tau || !t || !ldt)
    return;

  int nn = *n, kk = *k, ldv_val = *ldv, ldt_val = *ldt;
  int forward = (*direct == 'F' || *direct == 'f');
  int columnwise = (*storev == 'C' || *storev == 'c');

  if (nn <= 0 || kk <= 0)
    return;

  for (int j = 0; j < kk; j++) {
    for (int i = 0; i < kk; i++) {
      t[i + j * ldt_val] = 0.0;
    }
  }

  if (forward) {
    for (int i = 0; i < kk; i++) {
      if (tau[i] == 0.0)
        continue;

      t[i + i * ldt_val] = tau[i];

      for (int j = 0; j < i; j++) {
        double sum = 0.0;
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
    for (int i = kk - 1; i >= 0; i--) {
      if (tau[i] == 0.0)
        continue;

      t[i + i * ldt_val] = tau[i];

      for (int j = i + 1; j < kk; j++) {
        double sum = 0.0;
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



