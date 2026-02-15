/* SORMR3: Apply orthogonal matrix from RZ factorization (reuse SORMRQ) */
#include <math.h>
#include <string.h>

extern void sormrq_(const char *side, const char *trans, const int *m,
                    const int *n, const int *k, const float *a, const int *lda,
                    const float *tau, float *c, const int *ldc, float *work,
                    const int *lwork, int *info);

LAPACK_KERNEL void sormr3_(const char *side, const char *trans, const int *m, const int *n,
             const int *k, const int *l, const float *a, const int *lda,
             const float *tau, float *c, const int *ldc, float *work,
             int *info) {
  (void)l; /* L is not needed when reusing RQ application routine */
  int lwork = (*side == 'L' || *side == 'l') ? *n : *m;
  sormrq_(side, trans, m, n, k, a, lda, tau, c, ldc, work, &lwork, info);
}

