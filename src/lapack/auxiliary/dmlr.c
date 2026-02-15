/* dmlr - Apply Householder reflector from the right: C := C*(I - tau*v*v**T) */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void dmlr_(int *m, int *n, double *tau, double *v, int *ldv,
                         double *c, int *ldc, double *work) {
  if (*m <= 0 || *n <= 0)
    return;
  if (!v || !c || !work)
    return;

  int mm = *m, nn = *n, ldvv = *ldv, ldcc = *ldc;
  double tauu = *tau;

  if (tauu == 0.0)
    return;

  // work := C*v (m-vector)
  for (int i = 0; i < mm; i++) {
    double sum = 0.0;
    for (int j = 0; j < nn; j++) {
      sum += c[i + j * ldcc] * v[j];
    }
    work[i] = sum;
  }

  // C := C - tau*work*v**T
  for (int j = 0; j < nn; j++) {
    double vj = v[j];
    for (int i = 0; i < mm; i++) {
      c[i + j * ldcc] -= tauu * work[i] * vj;
    }
  }
}


