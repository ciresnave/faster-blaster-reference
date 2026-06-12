/* ddgmm - Double precision diagonal general matrix multiply */
#include <blas_reference.h>

static char fb_ddgmm_normalize_side(char side) {
    if (side >= 'a' && side <= 'z') {
        return (char)(side - ('a' - 'A'));
    }
    return side;
}

static int fb_ddgmm_diag_start(int len, int incx) {
    return (incx > 0) ? 0 : (1 - len) * incx;
}

LAPACK_AUX FBR_EXPORT void ddgmm_(char *side, int *m, int *n, double *a, int *lda,
                          double *x, int *incx, double *b, int *ldb,
                          int *info) {
    int mm;
    int nn;
    int lda_val;
    int ldb_val;
    int incx_val;
    char side_type;

    if (!side || !m || !n || !lda || !incx || !ldb || !info) {
        return;
    }

    mm = *m;
    nn = *n;
    lda_val = *lda;
    ldb_val = *ldb;
    incx_val = *incx;
    side_type = fb_ddgmm_normalize_side(*side);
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
  if (lda_val < ((mm > 0) ? mm : 1)) {
      *info = -5;
      return;
  }
  if (incx_val == 0) {
      *info = -7;
      return;
  }
  if (ldb_val < ((mm > 0) ? mm : 1)) {
      *info = -9;
      return;
  }
  if (mm == 0 || nn == 0) {
      return;
  }
  if (!a || !x || !b) {
      return;
  }

  if (side_type == 'L') {
      int ix0 = fb_ddgmm_diag_start(mm, incx_val);
      for (int j = 0; j < nn; j++) {
          int ix = ix0;
          for (int i = 0; i < mm; i++) {
              b[i + (j * ldb_val)] = x[ix] * a[i + (j * lda_val)];
              ix += incx_val;
          }
    }
  } else {
      int ix = fb_ddgmm_diag_start(nn, incx_val);
      for (int j = 0; j < nn; j++) {
          double diagonal = x[ix];
          for (int i = 0; i < mm; i++) {
              b[i + (j * ldb_val)] = a[i + (j * lda_val)] * diagonal;
          }
          ix += incx_val;
      }
  }
}
