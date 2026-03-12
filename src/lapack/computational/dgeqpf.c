/* dgeqpf - QR factorization with column pivoting (double, deprecated)
 * Wrapper to dgeqp3 for backward compatibility
 * DEPRECATED: Use dgeqp3 instead for better performance */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"

LAPACK_KERNEL FBR_EXPORT void dgeqp3_(const int *m, const int *n, double *A, const int *lda, int *jpvt,
             double *tau, double *work, const int *lwork, int *info);

LAPACK_KERNEL FBR_EXPORT void dgeqpf_(const int *m, const int *n, double *a, const int *lda, int *jpvt,
             double *tau, double *work, int *info) {
  /* Parameter validation */
  *info = 0;
  if (*m < 0) {
    *info = -1;
    return;
  }
  if (*n < 0) {
    *info = -2;
    return;
  }
  if (*lda < *m) {
    *info = -4;
    return;
  }

  /* Call improved dgeqp3 with appropriate workspace */
  int lw = (*n > 0) ? (3 * (*n) + 1) : 1;
  dgeqp3_(m, n, a, lda, jpvt, tau, work, &lw, info);
}


