#include "blas_complex.h"
/* ztbcon - double_complex triangular band condition */ #include<math.h> void  \
LAPACK_AUX
ztbcon_(char *norm, char *uplo, char *diag, int *n, int *kd, float *ab,        \
        int *ldab, float *anorm, float *rcond, float *work, float *rwork,      \
        int *info){                                                            \
    int nn = *n, kdd = *kd, ldabb = *ldab;                                     \
    char nm = *norm, up = *uplo, di = *diag; *info = 0;                        \
    if (!ab || !anorm){ *info = -1;                                            \
                        return;} if (nn < 0){ *info = -4;                      \
                                              return;} if (kdd < 0){           \
            *info = -5; return;} if (nn == 0){ *rcond = 1.0f;                  \
                                               return;} double an = *anorm;    \
    if (an <= 0.0){ *rcond = 0.0f;                                             \
                    return;} // Estimate ||inv(A)||_1 for complex triangular
                             // band double ainvnorm = 0.0;     for (int i = 0;
                             // i < nn; i++) {         int k_diag = (up == 'U')
                             // ? kdd : 0; int idx = 2*(k_diag + i*ldabb);
                             // double ar = ab[idx], ai = ab[idx+1]; double mag
                             // = (di == 'U') ? 1.0 : sqrt(ar*ar + ai*ai); if
                             // (mag > 0.0) ainvnorm += 1.0 / mag;     } *rcond
                             // = (float)(1.0 / (an * ainvnorm)); }



