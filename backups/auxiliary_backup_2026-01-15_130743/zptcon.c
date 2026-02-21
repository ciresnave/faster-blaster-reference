#include "blas_complex.h"
/* zptcon - double_complex tridiagonal condition number */ #include<           \
LAPACK_AUX
    math.h> void                                                               \
zptcon_(int *n, float *d, float *e, float *anorm, float *rcond, float *work,   \
        int *info){                                                            \
    int nn = *n; *info = 0;                                                    \
    if (!d || !e || !anorm){ *info = -1; return;} if (nn < 0){                 \
            *info = -1; return;} if (nn == 0){ *rcond = 1.0f;                  \
                                               return;} double an = *anorm;    \
    if (an <= 0.0){ *rcond = 0.0f;                                             \
                    return;} // Positive definite tridiagonal: estimate
                             // ||inv(A)|| including off-diagonal     double
                             // ainvnorm = 0.0; for (int i = 0; i < nn; i++) {
                             // double di = fabs(d[i]);         if (di > 0.0) {
                             // ainvnorm += 1.0 / di; // Add off-diagonal
                             // contribution             if (i > 0) { int eidx =
                             // 2*(i-1);                 double er = e[eidx], ei
                             // = e[eidx+1];                 double emag =
                             // sqrt(er*er + ei*ei);                 if (emag >
                             // 0.0) { ainvnorm += emag / (di * di); } } } }
                             // *rcond = (float)(1.0 / (an * ainvnorm)); }



