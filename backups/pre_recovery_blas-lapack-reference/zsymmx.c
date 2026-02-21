#include "blas_complex.h"
/* zsymmx - double_complex symmetric matrix multiply C := alpha*A*B + beta*C   \
 * or C := alpha*B*A + beta*C */                                               \
#include<ctype.h> void zsymmx_(char *side, char *uplo, int *m, int *n,         \
LAPACK_AUX
                               double *alpha, double *a, int *lda, double *b,  \
                               int *ldb, double *beta, double *c, int *ldc){   \
    if (!a || !b || !c) return;                                                \
    int mm = *m, nn = *n, ldaa = *lda, ldbb = *ldb, ldcc = *ldc;               \
    char sd = toupper(*side); char up = toupper(*uplo);                        \
    double alpha_r = alpha[0], alpha_i = alpha[1];                             \
    double beta_r = beta[0], beta_i = beta[1];                                 \
    if (mm <= 0 ||                                                             \
        nn <= 0) return; // Scale C by beta     for (int j = 0; j < nn; j++) {
                         // for (int i = 0; i < mm; i++) {             int idx =
                         // 2*(i + j*ldcc);             double cr = c[idx], ci =
                         // c[idx+1];             c[idx] = beta_r*cr -
                         // beta_i*ci;             c[idx+1] = beta_r*ci +
                         // beta_i*cr;         }     }          if (sd == 'L') {
                         // // C := alpha*A*B + beta*C where A is m-by-m
                         // symmetric         for (int j = 0; j < nn; j++) { for
                         // (int i = 0; i < mm; i++) {                 double
                         // sum_r = 0.0, sum_i = 0.0; if (up == 'U') { // Upper
                         // triangular storage                     for (int k =
                         // 0; k <= i; k++) {                         int idx_a
                         // = 2*(k + i*ldaa);                         int idx_b
                         // = 2*(k + j*ldbb);                         double ar
                         // = a[idx_a], ai = a[idx_a+1]; double br = b[idx_b],
                         // bi = b[idx_b+1];                         sum_r +=
                         // ar*br - ai*bi;                         sum_i +=
                         // ar*bi + ai*br;                     } for (int k =
                         // i+1; k < mm; k++) {                         int
                         // idx_a = 2*(i + k*ldaa);                         int
                         // idx_b = 2*(k + j*ldbb); double ar = a[idx_a], ai =
                         // a[idx_a+1];                         double br =
                         // b[idx_b], bi = b[idx_b+1]; sum_r += ar*br - ai*bi;
                         // sum_i += ar*bi + ai*br;                     } } else
                         // {                     // Lower triangular storage
                         // for (int k = 0; k < i; k++) { int idx_a = 2*(i +
                         // k*ldaa);                         int idx_b = 2*(k +
                         // j*ldbb);                         double ar =
                         // a[idx_a], ai = a[idx_a+1]; double br = b[idx_b], bi
                         // = b[idx_b+1];                         sum_r += ar*br
                         // - ai*bi;                         sum_i += ar*bi +
                         // ai*br;                     }                     for
                         // (int k = i; k < mm; k++) { int idx_a = 2*(k +
                         // i*ldaa);                         int idx_b = 2*(k +
                         // j*ldbb);                         double ar =
                         // a[idx_a], ai = a[idx_a+1]; double br = b[idx_b], bi
                         // = b[idx_b+1];                         sum_r += ar*br
                         // - ai*bi;                         sum_i += ar*bi +
                         // ai*br;                     }                 } int
                         // idx_c = 2*(i + j*ldcc);                 c[idx_c] +=
                         // alpha_r*sum_r - alpha_i*sum_i; c[idx_c+1] +=
                         // alpha_r*sum_i + alpha_i*sum_r;             } }     }
                         // else {         // C := alpha*B*A + beta*C where A is
                         // n-by-n symmetric         for (int j = 0; j < nn;
                         // j++) {             for (int i = 0; i < mm; i++) {
                         // double sum_r = 0.0, sum_i = 0.0; for (int k = 0; k <
                         // nn; k++) {                     int idx_b = 2*(i +
                         // k*ldbb);                     int idx_a; if (up ==
                         // 'U') {                         idx_a = (k <= j) ?
                         // 2*(k + j*ldaa) : 2*(j + k*ldaa); } else { idx_a = (k
                         // >= j) ? 2*(k + j*ldaa) : 2*(j + k*ldaa); } double br
                         // = b[idx_b], bi = b[idx_b+1]; double ar = a[idx_a],
                         // ai = a[idx_a+1];                     sum_r += br*ar
                         // - bi*ai;                     sum_i += br*ai + bi*ar;
                         // }                                  int idx_c = 2*(i
                         // + j*ldcc);                 c[idx_c] += alpha_r*sum_r
                         // - alpha_i*sum_i;                 c[idx_c+1] +=
                         // alpha_r*sum_i + alpha_i*sum_r;             } }     }
                         // }



