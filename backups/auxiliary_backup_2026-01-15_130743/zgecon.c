#include "blas_complex.h"
/* zgecon - double_complex general matrix condition number */ #include<        \
LAPACK_AUX
    math.h> void                                                               \
zgecon_(char *norm, int *n, float *a, int *lda, float *anorm, float *rcond,    \
        float *work, float *rwork, int *info){                                 \
    int nn = *n, ldaa = *lda; *info = 0;                                       \
    if (!a || !anorm){ *info = -1; return;} if (nn < 0){                       \
            *info = -2; return;} if (nn == 0){ *rcond = 1.0f;                  \
                                               return;} double an = *anorm;    \
    if (an <=                                                                  \
        0.0){ *rcond = 0.0f;                                                   \
              return;} // Estimate ||inv(A)||_1 using diagonal approximation for
                       // complex matrix     double ainvnorm = 0.0;     for (int
                       // i = 0; i < nn; i++) {         int idx = 2*(i +
                       // i*ldaa);         double ar = a[idx], ai = a[idx+1];
                       // double mag = sqrt(ar*ar + ai*ai);         if (mag >
                       // 0.0) ainvnorm += 1.0 / mag;     }          *rcond =
                       // (float)(1.0 / (an * ainvnorm)); }



