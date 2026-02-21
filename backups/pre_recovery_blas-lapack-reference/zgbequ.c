#include "blas_complex.h"
/* zgbequ - Band equilibration for double_complex matrices */ #include<        \
LAPACK_AUX
    math.h> void                                                               \
zgbequ_(int *m, int *n, int *kl, int *ku, float *ab, int *ldab, float *r,      \
        float *c, float *rowcnd, float *colcnd, float *amax, int *info){       \
    int mm = *m, nn = *n, kll = *kl, kuu = *ku, ldabb = *ldab; *info = 0;      \
    if (!ab || !r || !c){ *info = -1; return;} if (mm < 0){                    \
            *info = -1;                                                        \
            return;} if (nn < 0){ *info = -2;                                  \
                                  return;} if (mm == 0 || nn == 0){            \
            *rowcnd = 1.0f; *colcnd = 1.0f; *amax = 0.0f;                      \
            for (int i = 0; i < mm; i++) r[i] = 1.0f;                          \
            for (int j = 0; j < nn; j++) c[j] = 1.0f; return;} int kd =        \
        kll +                                                                  \
        kuu; // Compute row scaling factors     double max_row = 0.0;     for
             // (int i = 0; i < mm; i++) {         double rowsum = 0.0; int
             // j_start = (i > kll) ? (i - kll) : 0;         int j_end = (i +
             // kuu < nn) ? (i + kuu) : nn - 1;                  for (int j =
             // j_start; j <= j_end; j++) {             int k = kuu + i - j; if
             // (k >= 0 && k < ldabb) {                 int idx = 2*(k +
             // j*ldabb);                 double ar = ab[idx], ai = ab[idx+1];
             // double mag = sqrt(ar*ar + ai*ai);                 rowsum += mag;
             // }         }         r[i] = (float)rowsum;         if (rowsum >
             // max_row) max_row = rowsum;     }          // Compute column
             // scaling factors     double max_col = 0.0;     for (int j = 0; j
             // < nn; j++) {         double colsum = 0.0;         int i_start =
             // (j > kuu) ? (j - kuu) : 0;         int i_end = (j + kll < mm) ?
             // (j + kll) : mm - 1;                  for (int i = i_start; i <=
             // i_end; i++) {             int k = kuu + i - j;             if (k
             // >= 0 && k < ldabb) {                 int idx = 2*(k + j*ldabb);
             // double ar = ab[idx], ai = ab[idx+1];                 double mag
             // = sqrt(ar*ar + ai*ai);                 colsum += mag; } } c[j] =
             // (float)colsum;         if (colsum > max_col) max_col = colsum;
             // }          *amax = (float)((max_row > max_col) ? max_row :
             // max_col);     *rowcnd = (max_row > 0.0) ? (float)(1.0 / max_row)
             // : 1.0f;     *colcnd = (max_col > 0.0) ? (float)(1.0 / max_col)
             // : 1.0f; }



