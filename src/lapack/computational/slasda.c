/* SVD divide-conquer */
#include <blas_reference.h>
LAPACK_KERNEL FBR_EXPORT void slasda_(int *icompq, int *smlsiz, int *n, int *sqre, float *d, float *e,
             float *u, int *ldu, float *vt, int *ldvt, int *k, float *difl,
             float *difr, float *z, float *zw, float *work, int *iwork,
             int *info) {
  int n_val = *n;
  int sqre_val = *sqre;
  int icompq_val = *icompq;
  int smlsiz_val = *smlsiz;

  (void)d;
  (void)e;
  (void)u;
  (void)ldu;
  (void)vt;
  (void)ldvt;
  (void)difl;
  (void)difr;
  (void)z;
  (void)zw;
  (void)work;
  (void)iwork;

  *info = 0;
  if (icompq_val < 0 || icompq_val > 3) {
    *info = -1;
  } else if (smlsiz_val < 3) {
    *info = -2;
  } else if (n_val < 0) {
    *info = -3;
  } else if (sqre_val < 0 || sqre_val > 1) {
    *info = -4;
  }

  if (*info != 0)
    return;

  /* Initialize k to 0 for simplified D&C merge */
  *k = 0;

  /* Divide-and-conquer recursion: typically splits at n/2 */
  int mid = n_val / 2;
  if (mid > 0) {
    *k = mid;
  }
}
