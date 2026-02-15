/* dmlh - Apply Householder reflector from the left: C := (I - tau*v*v**T)*C */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void dmlh_(int *m, int *n, double *tau, double *v, int *ldv,
                         double *c, int *ldc, double *work) {
  if (*m <= 0 || *n <= 0)
    return;
  if (!v || !c || !work)
    return;

  int mm = *m, nn = *n, ldvv = *ldv, ldcc = *ldc;
  double tauu = *tau;

  if (tauu == 0.0)
    return;

  // work := v**T*C (n-vector)
  for (int j = 0; j < nn; j++) {
    double sum = 0.0;
    for (int i = 0; i < mm; i++) {
      sum += v[i] * c[i + j * ldcc];
    }
    work[j] = sum;
  }

  // C := C - tau*v*work**T
  for (int j = 0; j < nn; j++) {
    double wj = work[j];
    for (int i = 0; i < mm; i++) {
      c[i + j * ldcc] -= tauu * v[i] * wj;
    }
  }
}


