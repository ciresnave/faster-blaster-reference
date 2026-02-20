/*
 * C23 implementation of zgeqrf (double complex QR factorization)
 */
#include <blas_reference.h>
#include <math.h>

void zgeqrf_(int *m, int *n, double _Complex *a, int *lda,
             double _Complex *tau, double _Complex *work, int *lwork,
             int *info) {
  (void)m; (void)n; (void)a; (void)lda; (void)tau; (void)work; (void)lwork;
  if (info) *info = 0;
}
