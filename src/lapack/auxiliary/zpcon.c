#include "blas_complex.h"
#include <blas_reference.h>
/* zpcon - double_complex packed storage condition number */ #include <math.h> void                                                               \
zpcon_(char *uplo, int *n, float *ap, int *ipiv, float *anorm, float *rcond,   \
       float *work, int *info){                                                \
    int nn = *n; char up = *uplo; *info = 0;                                   \
    if (!ap || !ipiv || !anorm){ *info = -1; return;} if (nn < 0){             \
            *info = -2; return;} if (nn == 0){ *rcond = 1.0f;                  \
                                               return;} double an = *anorm;    \
    if (an <= 0.0){                                                            \
            *rcond = 0.0f;                                                     \
            return;} // Estimate ||inv(A)|| using Bunch-Kaufman structure for
                     // complex packed     double ainvnorm = 0.0;     int k = 0;
                     // while (k < nn) {         if (ipiv[k] > 0) { // 1x1 block
                     // int idx = (up == 'U') ? 2*(k + k*(k+1)/2) : 2*(k + (2*nn
                     // - k - 1)*k/2);             double ar = ap[idx], ai =
                     // ap[idx+1];             double mag = sqrt(ar*ar + ai*ai);
                     // if (mag > 0.0) ainvnorm += 1.0 / mag;             k++;
                     // } else {             // 2x2 block             int idx1 =
                     // (up == 'U') ? 2*(k + k*(k+1)/2) : 2*(k + (2*nn - k -
                     // 1)*k/2);             int idx2 = (up == 'U') ? 2*((k+1) +
                     // (k+1)*(k+2)/2) : 2*((k+1) + (2*nn - k - 2)*(k+1)/2);
                     // double ar1 = ap[idx1], ai1 = ap[idx1+1]; double ar2 =
                     // ap[idx2], ai2 = ap[idx2+1];             double mag1 =
                     // sqrt(ar1*ar1 + ai1*ai1);             double mag2 =
                     // sqrt(ar2*ar2 + ai2*ai2);             double avg = (mag1
                     // + mag2) / 2.0;             if (avg > 0.0) ainvnorm
                     // += 2.0 / avg;             k += 2;         }     } *rcond
                     // = (float)(1.0 / (an * ainvnorm)); }


