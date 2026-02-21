#include "blas_complex.h"
/* zlanbs - Compute norm of double_complex band symmetric matrix */ #include<  \
LAPACK_AUX
    math.h> #include<ctype.h> double                                           \
zlanbs_(char *norm, int *m, int *n, int *kl, int *ku, double *ab, int *ldab,   \
        double *work){                                                         \
    if (!ab) return 0.0; if (*m <= 0 || *n <= 0) return 0.0;                   \
    int mm = *m, nn = *n, kll = *kl, kuu = *ku, ldabb = *ldab;                 \
    char nrm = toupper(*norm); double value = 0.0;                             \
    if (nrm ==                                                                 \
        'M') { // Max absolute value         for (int j = 0; j < nn; j++) { int
               // k_start = (kuu > j) ? (kuu - j) : 0;             int k_end =
               // (j + kll < mm) ? (kuu + kll) : (kuu + mm - j - 1); for (int k
               // = k_start; k <= k_end && k < ldabb; k++) {                 int
               // idx = 2*(k + j*ldabb);                 double ar = ab[idx], ai
               // = ab[idx+1];                 double mag = sqrt(ar*ar + ai*ai);
               // if (mag > value) value = mag;             }         }     }
               // else if (nrm == '1' || nrm == 'O') {         // 1-norm (max
               // column sum)         for (int j = 0; j < nn; j++) { double sum
               // = 0.0;             int k_start = (kuu > j) ? (kuu - j) : 0;
               // int k_end = (j + kll < mm) ? (kuu + kll) : (kuu + mm - j - 1);
               // for (int k = k_start; k <= k_end && k < ldabb; k++) { int idx
               // = 2*(k + j*ldabb);                 double ar = ab[idx], ai =
               // ab[idx+1];                 sum += sqrt(ar*ar + ai*ai); } if
               // (sum > value) value = sum;         }     } else if (nrm == 'F'
               // || nrm == 'E') {         // Frobenius norm         double
               // scale = 0.0, sumsq = 1.0;         for (int j = 0; j < nn; j++)
               // {             int k_start = (kuu > j) ? (kuu - j) : 0; int
               // k_end = (j + kll < mm) ? (kuu + kll) : (kuu + mm - j - 1); for
               // (int k = k_start; k <= k_end && k < ldabb; k++) { int idx =
               // 2*(k + j*ldabb);                 double ar = ab[idx], ai =
               // ab[idx+1];                 if (ar != 0.0) { double absxi =
               // fabs(ar);                     if (scale < absxi) { sumsq = 1.0
               // + sumsq * (scale/absxi) * (scale/absxi); scale = absxi; } else
               // {                         sumsq += (absxi/scale) *
               // (absxi/scale);                     }                 } if (ai
               // != 0.0) {                     double absxi = fabs(ai); if
               // (scale < absxi) {                         sumsq = 1.0 + sumsq
               // * (scale/absxi) * (scale/absxi);                         scale
               // = absxi;                     } else { sumsq += (absxi/scale) *
               // (absxi/scale);                     }                 } } }
               // value = scale * sqrt(sumsq);     }          return value; }



