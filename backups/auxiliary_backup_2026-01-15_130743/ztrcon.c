#include "blas_complex.h"
/* ztrcon - double_complex triangular condition number */ #include<            \
LAPACK_AUX
    math.h> void                                                               \
ztrcon_(char *norm, char *uplo, char *diag, int *n, float *a, int *lda,        \
        float *anorm, float *rcond, float *work, float *rwork, int *info){     \
    int nn = *n, ldaa = *lda; char di = *diag; *info = 0;                      \
    if (!a || !anorm){ *info = -1; return;} if (nn < 0){                       \
            *info = -4; return;} if (nn == 0){ *rcond = 1.0f;                  \
                                               return;} double an = *anorm;    \
    if (an <=                                                                  \
        0.0){ *rcond = 0.0f;                                                   \
              return;} // Estimate ||inv(A)||_1 for complex triangular matrix
                       // double ainvnorm = 0.0;     for (int i = 0; i < nn;
                       // i++) {         int idx = 2*(i + i*ldaa); double ar =
                       // a[idx], ai = a[idx+1];         double mag = (di ==
                       // 'U') ? 1.0 : sqrt(ar*ar + ai*ai);         if (mag >
                       // 0.0) ainvnorm += 1.0 / mag;     }          *rcond =
                       // (float)(1.0 / (an * ainvnorm)); }



