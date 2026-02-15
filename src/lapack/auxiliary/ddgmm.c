/* ddgmm - Double precision diagonal general matrix multiply */
#include <ctype.h>
#include <blas_reference.h>

LAPACK_AUX void ddgmm_(char *side, int *m, int *n, double *a, int *lda,
                          double *x, int *incx, double *b, int *ldb,
                          int *info) {
  int mm = *m, nn = *n, lda_val = *lda, ldb_val = *ldb, incx_val = *incx;
  char side_type = toupper(*side);
  *info = 0;

  if (side_type != 'L' && side_type != 'R') {
    *info = -1;
    return;
  }
  if (mm < 0) {
    *info = -2;
    return;
  }
  if (nn < 0) {
    *info = -3;
    return;
  }
  if (lda_val < mm) {
    *info = -5;
    return;
  }
  if (ldb_val < mm) {
    *info = -9;
    return;
  }

  if (side_type == 'L') {
    // B := diag(X) * A
    for (int j = 0; j < nn; j++) {
      int ix = 0;
      for (int i = 0; i < mm; i++) {
        b[i + j * ldb_val] = x[ix] * a[i + j * lda_val];
        ix += incx_val;
      }
    }
  } else {
    // B := A * diag(X)
    for (int j = 0; j < nn; j++) {
      int ix = j * incx_val;
      for (int i = 0; i < mm; i++) {
        b[i + j * ldb_val] = a[i + j * lda_val] * x[ix];
      }
    }
  }
}


