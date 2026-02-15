/* DORMRZ: Apply orthogonal matrix Z from RZ factorization via DORMRQ */
#include <math.h>
#include <string.h>

extern void dormrq_(const char *side, const char *trans, const int *m,
                    const int *n, const int *k, const double *a, const int *lda,
                    const double *tau, double *c, const int *ldc, double *work,
                    const int *lwork, int *info);

LAPACK_KERNEL void dormrz_(const char *side, const char *trans, const int *m, const int *n,
             const int *k, const int *l, const double *a, const int *lda,
             const double *tau, double *c, const int *ldc, double *work,
             const int *lwork, int *info) {
  (void)l;
  int lwrk = (*side == 'L' || *side == 'l') ? *n : *m;
  dormrq_(side, trans, m, n, k, a, lda, tau, c, ldc, work, &lwrk, info);
}

