#include "blas_complex.h"
/* zmlm - double_complex matrix multiply C := A*B */ void
LAPACK_AUX
zmlm_(int *m, int *n, int *k, double *a, int *lda, double *b, int *ldb,
      double *c, int *ldc) {
  if (!a || !b || !c)
    return;
  if (*m <= 0 || *n <= 0 || *k <= 0)
    return;
  int mm = *m, nn = *n, kk = *k;
  int ldaa = *lda, ldbb = *ldb,
      ldcc = *ldc; // C := A*B (complex multiply)     for (int j = 0; j < nn;
                   // j++) {         for (int i = 0; i < mm; i++) { double sum_r
                   // = 0.0, sum_i = 0.0;             for (int l = 0; l < kk;
                   // l++) {                 int idx_a = 2*(i + l*ldaa); int
                   // idx_b = 2*(l + j*ldbb);                 double ar =
                   // a[idx_a], ai = a[idx_a+1];                 double br =
                   // b[idx_b], bi = b[idx_b+1];                 sum_r += ar*br
                   // - ai*bi;                 sum_i += ar*bi + ai*br; } int
                   // idx_c = 2*(i + j*ldcc);             c[idx_c] = sum_r;
                   // c[idx_c+1] = sum_i;         }     } }



