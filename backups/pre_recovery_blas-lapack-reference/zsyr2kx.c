#include "blas_complex.h"
/* zsyr2kx - double_complex symmetric rank-2k update */ void
LAPACK_AUX
zsyr2kx_(char *uplo, char *trans, int *n, int *k, float *alpha, float *a,
         int *lda, float *b, int *ldb, float *beta, float *c, int *ldc) {
  int nn = *n, kk = *k, ldaa = *lda, ldbb = *ldb, ldcc = *ldc;
  char up = *uplo, tr = *trans;
  if (!a || !b || !c)
    return;
  if (nn <= 0 || kk < 0)
    return; // alpha and beta are complex [re, im]     double alpha_r =
            // alpha[0], alpha_i = alpha[1];     double beta_r = alpha[2],
            // beta_i = alpha[3];          // Scale C by beta     for (int j =
            // 0; j < nn; j++) {         int i_start = (up == 'U') ? 0 : j; int
            // i_end = (up == 'U') ? j : nn-1;         for (int i = i_start; i
            // <= i_end; i++) {             int idx = 2*(i + j*ldcc); double cr
            // = c[idx], ci = c[idx+1];             c[idx] = beta_r*cr -
            // beta_i*ci;             c[idx+1] = beta_r*ci + beta_i*cr; }     }
            // // C := alpha*A*B^T + alpha*B*A^T + beta*C (N case, no transpose)
            // if (tr == 'N') {         for (int j = 0; j < nn; j++) { int
            // i_start = (up == 'U') ? 0 : j;             int i_end = (up ==
            // 'U') ? j : nn-1;             for (int i = i_start; i <= i_end;
            // i++) {                 double sum_r = 0.0, sum_i = 0.0; for (int
            // p = 0; p < kk; p++) {                     // A[i,p] * B[j,p]^T
            // (no conjugate)                     int aidx = 2*(i + p*ldaa); int
            // bjdx = 2*(j + p*ldbb);                     double ar = a[aidx],
            // ai = a[aidx+1];                     double bjr = b[bjdx], bji =
            // b[bjdx+1];                     sum_r += ar*bjr - ai*bji; sum_i +=
            // ar*bji + ai*bjr;                                          //
            // B[i,p] * A[j,p]^T (no conjugate)                     int bidx =
            // 2*(i + p*ldbb);                     int ajdx = 2*(j + p*ldaa);
            // double br = b[bidx], bi = b[bidx+1];                     double
            // ajr = a[ajdx], aji = a[ajdx+1];                     sum_r +=
            // br*ajr - bi*aji;                     sum_i += br*aji + bi*ajr; }
            // int idx = 2*(i + j*ldcc);                 c[idx] += alpha_r*sum_r
            // - alpha_i*sum_i;                 c[idx+1] += alpha_r*sum_i +
            // alpha_i*sum_r;             }         }     } }



