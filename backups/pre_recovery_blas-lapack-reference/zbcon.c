#include "blas_complex.h"
/* zbcon - double_complex band condition number */ #include<math.h> void       \
LAPACK_AUX
zbcon_(char *norm, int *n, float *ab, int *ldab, float *anorm, float *rcond,   \
       float *work, float *rwork, int *info){                                  \
    int nn = *n, ldabb = *ldab; *info = 0;                                     \
    if (!ab || !anorm){ *info = -1; return;} if (nn < 0){                      \
            *info = -2; return;} if (nn == 0){ *rcond = 1.0f;                  \
                                               return;} double an = *anorm;    \
    if (an <=                                                                  \
        0.0){ *rcond = 0.0f;                                                   \
              return;} // Estimate ||inv(A)||_1 using diagonal for complex band
                       // matrix     double ainvnorm = 0.0;     for (int i = 0;
                       // i < nn; i++) {         // Diagonal stored at ab[kd +
                       // i*ldab] (assuming kd is the bandwidth)         int idx
                       // = 2*i*ldabb; // Approximate diagonal access double ar
                       // = ab[idx], ai = ab[idx+1];         double mag =
                       // sqrt(ar*ar + ai*ai);         if (mag > 0.0) ainvnorm
                       // += 1.0 / mag;     }          *rcond = (float)(1.0 /
                       // (an * ainvnorm)); }



