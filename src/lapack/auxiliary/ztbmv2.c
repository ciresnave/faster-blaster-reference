#include "blas_attributes.h"
#include "blas_complex.h"
#include <ctype.h>
#include <string.h>
#include <math.h>

/* ztbmv2 - double_complex triangular band matrix-vector multiply y := A*x or A**T*x or A**H*x */

LAPACK_AUX
void ztbmv2_(char *uplo, char *trans, char *diag, int *n, int *k, double *a, int *lda, double *x, int *incx, double *y,
             int *incy) {
    if (!a || !x || !y)
        return;
    int nn = *n, kk = *k, ldaa = *lda;
    int incxx = *incx, incyy = *incy;
    char up = toupper(*uplo);
    char tr = toupper(*trans);
    char di = toupper(*diag);
    if (nn <= 0 || kk < 0)
        return;
    int lenx = nn;
    int leny = nn; // Zero y vector     if (incyy == 1) {         memset(y, 0,
                   // 2*leny*sizeof(double));     } else {         for (int i = 0; i <
                   // leny; i++) {             int iy = 2*i*incyy;             y[iy] =
                   // 0.0;             y[iy+1] = 0.0;         }     }          if (tr
                   // == 'N') {         // y := A*x         if (up == 'U') { // Upper
                   // triangular band             for (int j = 0; j < nn; j++) { int jx
                   // = 2*j*incxx;                 double xr = x[jx], xi = x[jx+1]; int
                   // kstart = (kk > j) ? (kk - j) : 0;                 for (int k =
                   // kstart; k <= kk; k++) {                     int i = j - kk + k;
                   // if (i >= 0 && i < nn) {                         int idx = 2*(k +
                   // j*ldaa);                         double ar = a[idx], ai =
                   // a[idx+1];                         int iy = 2*i*incyy; if (di ==
                   // 'U' && i == j) {                             y[iy] += xr; y[iy+1]
                   // += xi;                         } else { y[iy] += ar*xr - ai*xi;
                   // y[iy+1] += ar*xi + ai*xr;                         } } } } } else
                   // {             // Lower triangular band             for (int j =
                   // 0; j < nn; j++) {                 int jx = 2*j*incxx; double xr =
                   // x[jx], xi = x[jx+1];                                  for (int k
                   // = 0; k <= kk; k++) {                     int i = j + k; if (i <
                   // nn) {                         int idx = 2*(k + j*ldaa); double ar
                   // = a[idx], ai = a[idx+1];                         int iy =
                   // 2*i*incyy;                                                  if
                   // (di == 'U' && i == j) {                             y[iy] += xr;
                   // y[iy+1] += xi;                         } else { y[iy] += ar*xr -
                   // ai*xi;                             y[iy+1] += ar*xi + ai*xr; } }
                   // }             }         }     } else if (tr == 'T') {         //
                   // y := A**T*x (transpose, no conjugate)         if (up == 'U') {
                   // for (int i = 0; i < nn; i++) {                 int ix =
                   // 2*i*incxx;                 double xr = x[ix], xi = x[ix+1]; int
                   // iy = 2*i*incyy;                                  for (int k = 0;
                   // k <= kk; k++) {                     int j = i + k; if (j < nn) {
                   // int jj = (j > i) ? (j - i) : 0;                         int
                   // kk_idx = kk - jj;                         int idx = 2*(kk_idx +
                   // j*ldaa);                         double ar = a[idx], ai =
                   // a[idx+1];                         int jy = 2*j*incyy; if (di ==
                   // 'U' && i == j) {                             y[iy] += xr; y[iy+1]
                   // += xi;                         } else { y[jy] += ar*xr - ai*xi;
                   // y[jy+1] += ar*xi + ai*xr;                         } } } } }     }
                   // else if (tr == 'C') {         // y := A**H*x (conjugate
                   // transpose)         if (up == 'U') {             for (int i = 0; i
                   // < nn; i++) {                 int ix = 2*i*incxx; double xr =
                   // x[ix], xi = x[ix+1];                                  for (int k
                   // = 0; k <= kk; k++) {                     int j = i + k; if (j <
                   // nn) {                         int jj = (j > i) ? (j - i) : 0; int
                   // kk_idx = kk - jj;                         int idx = 2*(kk_idx +
                   // j*ldaa);                         double ar = a[idx], ai =
                   // -a[idx+1];  // conjugate                         int jy =
                   // 2*j*incyy;                                                  if
                   // (di == 'U' && i == j) {                             y[jy] += xr;
                   // y[jy+1] += xi;                         } else { y[jy] += ar*xr -
                   // ai*xi;                             y[jy+1] += ar*xi + ai*xr; } }
                   // }             }         }     } }
}
