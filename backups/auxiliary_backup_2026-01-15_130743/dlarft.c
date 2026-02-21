#include <string.h>

LAPACK_AUX void dlarft_(char *direct, char *storev, int *n, int *k,
                           double *v, int *ldv, double *tau, double *t,
                           int *ldt) {
  int nn = *n, kk = *k, ldvv = *ldv, ldtt = *ldt;

  if (kk == 0)
    return;

  for (int i = 0; i < kk; i++) {
    for (int j = 0; j < kk; j++) {
      t[i + j * ldtt] = 0.0;
    }
    t[i + i * ldtt] = tau[i];
  }
}



