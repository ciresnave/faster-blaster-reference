#include "blas_complex.h"
/* zsyrkx - double_complex symmetric rank-k update */ #include<ctype.h> void   \
LAPACK_AUX
zsyrkx_(char *uplo, char *trans, int *n, int *k, double *alpha, double *a,     \
        int *lda, double *beta, double *c, int *ldc){                          \
    if (!a || !c) return; if (*n <= 0) return;                                 \
    int nn = *n, kk = *k, ldaa = *lda, ldcc = *ldc; char up = toupper(*uplo);  \
    char tr = toupper(*trans); double alpha_r = alpha[0], alpha_i = alpha[1];  \
    double beta_r = beta[0],                                                   \
    beta_i = beta                                                              \
        [1]; // Scale C by beta     for (int j = 0; j < nn; j++) {         int
             // i_start = (up == 'U') ? 0 : j;         int i_end = (up == 'U') ?
             // (j+1) : nn;         for (int i = i_start; i < i_end; i++) { int
             // idx = 2*(i + j*ldcc);             double cr = c[idx], ci =
             // c[idx+1];             c[idx] = beta_r*cr - beta_i*ci; c[idx+1] =
             // beta_r*ci + beta_i*cr;         }     }          if (kk <= 0)
             // return;          if (tr == 'N') {         // C := alpha*A*A**T +
             // beta*C         for (int j = 0; j < nn; j++) {             int
             // i_start = (up == 'U') ? 0 : j;             int i_end = (up ==
             // 'U') ? (j+1) : nn;             for (int i = i_start; i < i_end;
             // i++) {                 double sum_r = 0.0, sum_i = 0.0; for (int
             // l = 0; l < kk; l++) {                     int idx_i = 2*(i +
             // l*ldaa);                     int idx_j = 2*(j + l*ldaa); double
             // air = a[idx_i], aii = a[idx_i+1];                     double ajr
             // = a[idx_j], aji = a[idx_j+1];                     // Symmetric
             // (no conjugate): A[i,l] * A[j,l]                     sum_r +=
             // air*ajr - aii*aji;                     sum_i += air*aji +
             // aii*ajr;                 }                 int idx_c = 2*(i +
             // j*ldcc);                 c[idx_c] += alpha_r*sum_r -
             // alpha_i*sum_i;                 c[idx_c+1] += alpha_r*sum_i +
             // alpha_i*sum_r;             }         }     } else {         // C
             // := alpha*A**T*A + beta*C         for (int j = 0; j < nn; j++) {
             // int i_start = (up == 'U') ? 0 : j;             int i_end = (up
             // == 'U') ? (j+1) : nn;             for (int i = i_start; i <
             // i_end; i++) {                 double sum_r = 0.0, sum_i = 0.0;
             // for (int l = 0; l < kk; l++) {                     int idx_i =
             // 2*(l + i*ldaa);                     int idx_j = 2*(l + j*ldaa);
             // double air = a[idx_i], aii = a[idx_i+1]; double ajr = a[idx_j],
             // aji = a[idx_j+1];                     // Symmetric (no
             // conjugate): A[l,i] * A[l,j]                     sum_r += air*ajr
             // - aii*aji;                     sum_i += air*aji + aii*ajr; } int
             // idx_c = 2*(i + j*ldcc);                 c[idx_c] +=
             // alpha_r*sum_r - alpha_i*sum_i;                 c[idx_c+1] +=
             // alpha_r*sum_i + alpha_i*sum_r;             }         }     } }



