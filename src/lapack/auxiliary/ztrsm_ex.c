#include "blas_complex.h"
#include <blas_reference.h>
/* ztrsm_ex - Extended triangular solve for double_complex */ #include <math.h> void                                                               \
ztrsm_ex_(char *side, char *uplo, char *transa, char *diag, int *m, int *n,    \
          float *alpha, float *a, int *lda, float *b, int *ldb, int *info){    \
    int mm = *m, nn = *n, ldaa = *lda, ldbb = *ldb;                            \
    char si = *side, up = *uplo, tr = *transa, di = *diag; *info = 0;          \
    if (!a || !b){ *info = -1; return;} if (mm < 0){ *info = -4;               \
                                                     return;} if (nn < 0){     \
            *info = -5;                                                        \
            return;} if (mm == 0 ||                                            \
                         nn ==                                                 \
                             0) return; // alpha is complex [re, im]     double
                                        // alpha_r = alpha[0], alpha_i =
                                        // alpha[1];          // Check for zero
                                        // alpha     if (alpha_r == 0.0 &&
                                        // alpha_i == 0.0) {         for (int j
                                        // = 0; j < nn; j++) {             for
                                        // (int i = 0; i < mm; i++) { int idx =
                                        // 2*(i + j*ldbb); b[idx] = 0.0f;
                                        // b[idx+1] = 0.0f;             } }
                                        // return;     }          // Check for
                                        // zero diagonal elements     int nk =
                                        // (si == 'L') ? mm : nn;     if (di !=
                                        // 'U') {         for (int k = 0; k <
                                        // nk; k++) {             int idx = 2*(k
                                        // + k*ldaa);             double ar =
                                        // a[idx], ai = a[idx+1];             if
                                        // (ar == 0.0 && ai == 0.0) { *info = k
                                        // + 1;                 return; } } } //
                                        // Extended triangular solve: B :=
                                        // alpha*op(A)^-1*B or B :=
                                        // alpha*B*op(A)^-1     if (si == 'L') {
                                        // // Left side: B := alpha*op(A)^-1*B
                                        // for (int j = 0; j < nn; j++) { for
                                        // (int i = 0; i < mm; i++) { int bidx =
                                        // 2*(i + j*ldbb); double sum_r =
                                        // b[bidx], sum_i = b[bidx+1]; // Get
                                        // A[i,i]                 int aidx =
                                        // 2*(i + i*ldaa); double aii_r = (di ==
                                        // 'U') ? 1.0 : a[aidx]; double aii_i =
                                        // (di == 'U') ? 0.0 : a[aidx+1]; //
                                        // Divide: sum / aii double denom =
                                        // aii_r*aii_r + aii_i*aii_i; if (denom
                                        // > 0.0) {                     double
                                        // tmp_r = (sum_r*aii_r + sum_i*aii_i) /
                                        // denom;                     double
                                        // tmp_i = (sum_i*aii_r - sum_r*aii_i) /
                                        // denom; // Multiply by alpha b[bidx] =
                                        // (float)(alpha_r*tmp_r -
                                        // alpha_i*tmp_i); b[bidx+1] =
                                        // (float)(alpha_r*tmp_i +
                                        // alpha_i*tmp_r);                 } }
                                        // }     } else {         // Right side:
                                        // B := alpha*B*op(A)^-1         for
                                        // (int i = 0; i < mm; i++) { for (int j
                                        // = 0; j < nn; j++) { int bidx = 2*(i +
                                        // j*ldbb);                 double sum_r
                                        // = b[bidx], sum_i = b[bidx+1]; // Get
                                        // A[j,j]                 int aidx =
                                        // 2*(j + j*ldaa); double ajj_r = (di ==
                                        // 'U') ? 1.0 : a[aidx]; double ajj_i =
                                        // (di == 'U') ? 0.0 : a[aidx+1]; //
                                        // Divide: sum / ajj double denom =
                                        // ajj_r*ajj_r + ajj_i*ajj_i; if (denom
                                        // > 0.0) {                     double
                                        // tmp_r = (sum_r*ajj_r + sum_i*ajj_i) /
                                        // denom;                     double
                                        // tmp_i = (sum_i*ajj_r - sum_r*ajj_i) /
                                        // denom; // Multiply by alpha b[bidx] =
                                        // (float)(alpha_r*tmp_r -
                                        // alpha_i*tmp_i); b[bidx+1] =
                                        // (float)(alpha_r*tmp_i +
                                        // alpha_i*tmp_r);                 } }
                                        // }     } }


