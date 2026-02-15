/* STZRZF: RZ factorization wrapper using RQ factorization */
#include <math.h>
#include <string.h>

extern void sgerqf_(const int *m, const int *n, float *a, const int *lda,
                    float *tau, float *work, const int *lwork, int *info);

LAPACK_KERNEL void stzrzf_(const int *m, const int *n, float *a, const int *lda, float *tau,
             float *work, const int *lwork, int *info) {
  int mm = *m;
  int nn = *n;
  int lda_val = *lda;
  int lwork_val = *lwork;
  *info = 0;

  if (mm < 0) {
    *info = -1;
    return;
  }
  if (nn < mm) {
    *info = -2;
    return;
  }
  if (lda_val < (mm > 1 ? mm : 1)) {
    *info = -4;
    return;
  }

  int lw = (lwork_val > 0) ? lwork_val : mm;
  sgerqf_(&mm, &nn, a, &lda_val, tau, work, &lw, info);
}

