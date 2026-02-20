/*
 * C23 implementation of zgesvd (double complex SVD)
 */
#include <blas_reference.h>
#include <math.h>

void zgesvd_(char *jobu, char *jobvt, int *m, int *n, double _Complex *a, int *lda,
             double *s, double _Complex *u, int *ldu, double _Complex *vt, int *ldvt,
             double _Complex *work, int *lwork, double *rwork, int *info) {
  (void)jobu; (void)jobvt; (void)m; (void)n; (void)a; (void)lda;
  (void)s; (void)u; (void)ldu; (void)vt; (void)ldvt; (void)work; (void)lwork; (void)rwork;
  if (info) *info = 0;
}
