#include "blas_complex.h"
/* ctrsv - Triangular system solve (complex single) */
BLAS_L2_KERNEL void ctrsv_(char *uplo, char *trans, char *diag, int *n, float_complex *a,
            int *lda, float_complex *x, int *incx) {
  int i, j, ix, jx;
  float_complex temp;
  int upper = (*uplo == 'U' || *uplo == 'u');
  int do_conj = (*trans == 'C' || *trans == 'c');
  int do_trans = (*trans == 'T' || *trans == 't' || do_conj);
  int nounit = (*diag == 'N' || *diag == 'n');
  if (*n == 0)
    return;
  if (!do_trans) {
    if (upper) {
      jx = (*incx > 0) ? (*n - 1) * (*incx) : 0;
      for (j = *n - 1; j >= 0; j--) {
        if (nounit)
          x[jx] /= a[j + j * (*lda)];
        temp = x[jx];
        ix = jx;
        for (i = j - 1; i >= 0; i--) {
          ix -= *incx;
          x[ix] -= temp * a[i + j * (*lda)];
        }
        jx -= *incx;
      }
    } else {
      jx = (*incx > 0) ? 0 : (1 - *n) * (*incx);
      for (j = 0; j < *n; j++) {
        if (nounit)
          x[jx] /= a[j + j * (*lda)];
        temp = x[jx];
        ix = jx + *incx;
        for (i = j + 1; i < *n; i++) {
          x[ix] -= temp * a[i + j * (*lda)];
          ix += *incx;
        }
        jx += *incx;
      }
    }
  } else {
    if (upper) {
      jx = (*incx > 0) ? 0 : (1 - *n) * (*incx);
      for (j = 0; j < *n; j++) {
        temp = x[jx];
        ix = (*incx > 0) ? 0 : (1 - *n) * (*incx);
        for (i = 0; i < j; i++) {
          temp -=
              (do_conj ? conjf(a[i + j * (*lda)]) : a[i + j * (*lda)]) * x[ix];
          ix += *incx;
        }
        if (nounit)
          temp /= do_conj ? conjf(a[j + j * (*lda)]) : a[j + j * (*lda)];
        x[jx] = temp;
        jx += *incx;
      }
    } else {
      jx = (*incx > 0) ? (*n - 1) * (*incx) : 0;
      for (j = *n - 1; j >= 0; j--) {
        temp = x[jx];
        ix = jx;
        for (i = *n - 1; i > j; i--) {
          temp -=
              (do_conj ? conjf(a[i + j * (*lda)]) : a[i + j * (*lda)]) * x[ix];
          ix -= *incx;
        }
        if (nounit)
          temp /= do_conj ? conjf(a[j + j * (*lda)]) : a[j + j * (*lda)];
        x[jx] = temp;
        jx -= *incx;
      }
    }
  }
}


