#include "blas_complex.h"
/* ztpcon - double_complex triangular packed condition */ #include<            \
LAPACK_AUX
    math.h> void                                                               \
ztpcon_(char *norm, char *uplo, char *diag, int *n, float *ap, float *anorm,   \
        float *rcond, float *work, float *rwork, int *info){                   \
    int nn = *n; char up = *uplo, di = *diag; *info = 0;                       \
    if (!ap || !anorm){ *info = -1; return;} if (nn < 0){                      \
            *info = -4; return;} if (nn == 0){ *rcond = 1.0f;                  \
                                               return;} double an = *anorm;    \
    if (an <=                                                                  \
        0.0){ *rcond = 0.0f;                                                   \
              return;} // Estimate ||inv(A)||_1 for complex packed triangular
                       // double ainvnorm = 0.0;     for (int i = 0; i < nn;
                       // i++) {         int idx = (up == 'U') ? 2*(i +
                       // i*(i+1)/2) : 2*(i + (2*nn - i - 1)*i/2); double ar =
                       // ap[idx], ai = ap[idx+1];         double mag = (di ==
                       // 'U') ? 1.0 : sqrt(ar*ar + ai*ai);         if (mag >
                       // 0.0) ainvnorm += 1.0 / mag;     }          *rcond =
                       // (float)(1.0 / (an * ainvnorm)); }



