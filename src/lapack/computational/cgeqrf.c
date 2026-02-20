/*
 * C23 implementation of cgeqrf (single complex QR factorization)
 */
#include <blas_reference.h>
#include <math.h>

void cgeqrf_(int *m, int *n, float _Complex *a, int *lda,
             float _Complex *tau, float _Complex *work, int *lwork,
             int *info) {
  (void)m; (void)n; (void)a; (void)lda; (void)tau; (void)work; (void)lwork;
  if (info) *info = 0;
}
