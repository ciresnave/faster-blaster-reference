/* sgeqpf - QR factorization with column pivoting (float, deprecated)
 * Wrapper to sgeqp3 for backward compatibility
 * DEPRECATED: Use sgeqp3 instead for better performance */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void sgeqp3_(const int *m, const int *n, float *A, const int *lda, int *jpvt,
             float *tau, float *work, const int *lwork, int *info);

LAPACK_KERNEL FBR_EXPORT void sgeqpf_(const int *m, const int *n, float *a, const int *lda, int *jpvt,
             float *tau, float *work, int *info) {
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

  /* Call improved sgeqp3 with appropriate workspace */
  int lw = (*n > 0) ? (3 * (*n) + 1) : 1;
  sgeqp3_(m, n, a, lda, jpvt, tau, work, &lw, info);
}


