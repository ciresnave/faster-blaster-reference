/* zbdsvd */
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zbdsvd_(char *uplo, char *compq, int *n, double *d,
                           double *e, double *u, int *ldu, double *vt,
                           int *ldvt, double *q, int *iq, double *work,
                           int *iwork, int *info) {
  if (!d || !e) {
    *info = -1;
    return;
  }
  *info = 0;
}


