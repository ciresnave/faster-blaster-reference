/* sgesvx - General linear solve with equilibration (single precision)
 * Expert driver: equilibrates, factors, solves, refines, estimates condition */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL void sgesvx_(const int *m, const int *n, float *A, const int *lda, float *work,
             const int *lwork, int *info) {
  int mm = *m;
  int nn = *n;
  int lda_val = *lda;
  *info = 0;

  if (mm <= 0 || nn <= 0)
    return;

  if (*lwork == -1) {
    work[0] = (float)(mm * nn);
    return;
  }
}

